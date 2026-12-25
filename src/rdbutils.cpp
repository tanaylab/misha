/*
 * rdbutils.cpp
 *
 *  Created on: Mar 26, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <ctype.h>
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <memory>
#include <new>
#include <numeric>
#include <setjmp.h>
#include <stdarg.h>
#include <unistd.h>
#include <signal.h>
#include <sys/mman.h>
#if defined(__linux__)
    #include <sys/prctl.h>
#endif
#include <sys/resource.h>
#include <sys/select.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>

#ifndef _POSIX_C_SOURCE
	#define _POSIX_C_SOURCE 199309
	#include <time.h>
	#undef _POSIX_C_SOURCE
#endif

#if defined(__APPLE__)
    #include <libproc.h>
    #include <sys/proc_info.h>
#endif

#include "rdbinterval.h"
#include "rdbutils.h"
#include "BufferedFile.h"
#include "GenomeTrack2D.h"
#include "ReadAhead.h"
#include "System.h"
#include "Thread.h"
#include "TGLException.h"

//#define CSTACK_DEFNS

#include <Rinterface.h>
#include <Rembedded.h>
#include <R_ext/Parse.h>

#include "CpuCount.h"

using namespace std;
using namespace rdb;

//// A hack into R to change the default error report mechanism.
////
//// Surely this an ugly hack! R_GlobalContext is an internal object managed by R. Its type is not even exposed. RCNTXT structure is defined
//// in an internal header file (src/include/Defn.h) that we cannot access. We copied the definition of it from there and changed it a bit
//// to compile.
//
//typedef struct RCNTXT {
//    struct RCNTXT *nextcontext; /* The next context up the chain */
//    int callflag;       /* The context "type" */
//    sigjmp_buf cjmpbuf;     /* C stack and register information */
//    int cstacktop;      /* Top of the pointer protection stack */
//    int evaldepth;          /* evaluation depth at inception */
//    SEXP promargs;      /* Promises supplied to closure */
//    SEXP callfun;       /* The closure called */
//    SEXP sysparent;     /* environment the closure was called from */
//    SEXP call;          /* The call that effected this context*/
//    SEXP cloenv;        /* The environment */
//    SEXP conexit;       /* Interpreted "on.exit" code */
//    void (*cend)(void *);   /* C "on.exit" thunk */
//    void *cenddata;     /* data for C "on.exit" thunk */
//    void *vmax;             /* top of R_alloc stack */
//    int intsusp;                /* interrupts are suspended */
//    SEXP handlerstack;          /* condition handler stack */
//    SEXP restartstack;          /* stack of available restarts */
//    struct RPRSTACK *prstack;   /* stack of pending promises */
//#ifdef BYTECODE
//    SEXP *nodestack;
//# ifdef BC_INT_STACK
//    IStackval *intstack;
//# endif
//#endif
//    SEXP srcref;            /* The source line in effect */
//} RCNTXT, *context;

const string rdb::TRACK_FILE_EXT = ".track";
const string rdb::INTERV_FILE_EXT = ".interv";

const int64_t        RdbInitializer::LAUNCH_DELAY = 10; // in msec
// Upper bound (in msec) on the delay the LAST kid waits before starting work.
// LAUNCH_DELAY * (num_planned_kids - 1) used to be paid in full, which is O(N) in
// the fleet size: 89 kids meant the last one slept ~0.9 sec doing nothing. The
// stagger is spread over this budget instead, so its shape is preserved (kids
// still come up one after another rather than all at once) while its total cost
// stops growing with the number of kids. 150 msec == the old cost at 16 kids,
// i.e. the default fleet size is unaffected.
const int64_t        RdbInitializer::MAX_LAUNCH_STAGGER = 150; // in msec
const int64_t        RdbInitializer::MEM_SYNC_DELAY = 100;
const int64_t        RdbInitializer::REPORT_INTERVAL_DELAY = 3000;
uint64_t               RdbInitializer::s_shm_size;
uint64_t               RdbInitializer::s_res_const_size;
uint64_t               RdbInitializer::s_res_var_size;
uint64_t               RdbInitializer::s_max_res_size;
uint64_t               RdbInitializer::s_max_mem_usage;
bool                   RdbInitializer::s_res_size_from_ram = false;
bool                 RdbInitializer::s_is_kid = false;
int                  RdbInitializer::s_eval_depth = 0;
int                  RdbInitializer::s_kid_eval_depth = 0;
pid_t                RdbInitializer::s_parent_pid = 0;
sem_t               *RdbInitializer::s_shm_sem = SEM_FAILED;
sem_t               *RdbInitializer::s_alloc_suspend_sem = SEM_FAILED;
int                  RdbInitializer::s_kid_index;
unsigned             RdbInitializer::s_num_planned_kids = 0;
const rdb::IntervUtils *RdbInitializer::s_kids_iu = NULL;
vector<RdbInitializer::LiveStat>     RdbInitializer::s_running_pids;
// Kids given up on: still alive 30 s after SIGKILL, or left by a call whose scope leaked. A later
// call reaps them once they end, so that they do not stay zombies for the rest of the session.
static vector<pid_t> s_abandoned_pids;

static void reap_abandoned_kids()
{
	for (size_t i = 0; i < s_abandoned_pids.size();) {
		int status;
		pid_t res = waitpid(s_abandoned_pids[i], &status, WNOHANG);
		if (res == s_abandoned_pids[i] || (res < 0 && errno == ECHILD)) {
			s_abandoned_pids[i] = s_abandoned_pids.back();
			s_abandoned_pids.pop_back();
		} else
			++i;
	}
}
// Keys already used by rdb::once_per_call() during the current top-level .Call.
// Cleared by the outermost RdbInitializer.
static set<string> s_once_per_call_keys;

// True once r_unif_rand() has loaded R's generator state (GetRNGstate()) in this process and the
// state has not been saved back to .Random.seed since (C_save_rng_state, or the next top-level call).
static bool s_rng_state_loaded = false;

// GetRNGstate() and PutRNGstate() can raise an R error or warning (a .Random.seed of the wrong
// type or length; an allocation): they run under R_ToplevelExec, which catches it (C3, C4).
static void put_rng_state_callback(void *)
{
	PutRNGstate();
}

struct LoadRngStateData {
	bool reseed;   // a kid: move to a stream of its own
	int  kid_idx;
};

static void load_rng_state_callback(void *_data)
{
	LoadRngStateData *data = (LoadRngStateData *)_data;

	GetRNGstate();
	if (data->reseed) {
		// Every kid starts from the same state. Seed each one from a draw of that state mixed with
		// its kid index, so that the kids draw different numbers and a set.seed() before the call
		// still reproduces them.
		uint32_t seed = (uint32_t)(unif_rand() * 4294967296.0) ^ (0x9E3779B9u * (uint32_t)(data->kid_idx + 1));
		SEXP arg = PROTECT(Rf_ScalarInteger((int)(seed & 0x7fffffff)));
		SEXP call = PROTECT(Rf_lang2(Rf_findFun(Rf_install("set.seed"), R_BaseEnv), arg));
		Rf_eval(call, R_BaseEnv);
		UNPROTECT(2);
	}
}

RdbInitializer::Shm *RdbInitializer::s_shm = (RdbInitializer::Shm *)MAP_FAILED;
struct sigaction     RdbInitializer::s_old_sigint_act;
struct sigaction     RdbInitializer::s_old_sigchld_act;
mode_t               RdbInitializer::s_old_umask = 0;
TGLException::Error_handler RdbInitializer::s_old_error_handler = NULL;
int                  RdbInitializer::s_ref_count = 0;
volatile sig_atomic_t RdbInitializer::s_sigint_fired = 0;
volatile sig_atomic_t RdbInitializer::s_sigchld_fired = 0;
bool                 RdbInitializer::s_interrupt_reported = false;
unsigned             RdbInitializer::s_protect_counter = 0;

// To delete all unreleased shared memory run command:
// ipcrm `ipcs -m | awk '$6==0 {print("-m", $2)}'`
RdbInitializer::RdbInitializer()
{
// disable R check stack limit: required if eval is called not from the main thread
//R_CStackLimit=-1;
	if (!s_ref_count) {
		// Not in a call nested in another one: a Ctrl-C that came before it is the outer call's too
		s_sigint_fired = 0;
		s_interrupt_reported = false;

		// A previous call drew random numbers, and .gcall() did not save the generator state
		// (the function was called through .Call() directly): save it now, before anything that
		// could fail is set up, so that this call does not draw the same numbers again.
		if (s_rng_state_loaded) {
			R_ToplevelExec(put_rng_state_callback, NULL);
			s_rng_state_loaded = false;
		}

		s_old_umask = umask(07);

		s_shm_size = 0;
		s_is_kid = false;
		s_eval_depth = 0;
		s_kid_eval_depth = 0;
		s_parent_pid = getpid();
		s_shm_sem = SEM_FAILED;
		s_alloc_suspend_sem = SEM_FAILED;
		s_shm = (Shm *)MAP_FAILED;
		s_kid_index = 0;
		s_num_planned_kids = 0;
		s_kids_iu = NULL;
		for (size_t i = 0; i < s_running_pids.size(); ++i)
			s_abandoned_pids.push_back(s_running_pids[i].pid);
		s_running_pids.clear();
		s_once_per_call_keys.clear();

		s_old_error_handler = TGLException::set_error_handler(TGLException::throw_error_handler);

		struct sigaction new_act;

		// Rf_install a new SIGINT handler
		new_act.sa_handler = sigint_handler;
		sigemptyset(&new_act.sa_mask);
		new_act.sa_flags = SA_RESTART;
		sigaction(SIGINT, &new_act, &s_old_sigint_act);

		// Rf_install a new SIGCHLD handler
		new_act.sa_handler = sigchld_handler;
		sigemptyset(&new_act.sa_mask);
		new_act.sa_flags = SA_RESTART | SA_NOCLDSTOP;
		sigaction(SIGCHLD, &new_act, &s_old_sigchld_act);

		// record the currently opened file descriptors
		get_open_fds(m_old_open_fds);
	}

//  // Default error message that error() function generates includes the caller ("Error in long-blalalalalalala: ...")
//  // To prevent the caller to be printed we simply screw it up.
//  // (This ugly hack was made after learning verrorcall_dflt() function in R source code (error.c).)
//  RCNTXT *c = (RCNTXT *)R_GlobalContext;
//  if (c) {
//  	c->call = R_NilValue;
//  	if (c->nextcontext)
//  		c->nextcontext->call = R_NilValue;
//  }

	s_ref_count++;

	// deal with PROTECT / UNPROTECT
	m_old_protect_count = s_protect_counter;
}

RdbInitializer::~RdbInitializer()
{
	s_ref_count--;

	if (!s_ref_count) {
		release_process_state();

        // close all file descriptors opened during the session
        set<int> open_fds;
        get_open_fds(open_fds);
        for (set<int>::const_iterator ifd = open_fds.begin(); ifd != open_fds.end(); ++ifd) {
            if (m_old_open_fds.find(*ifd) == m_old_open_fds.end())
                close(*ifd);
        }

		// do not revert to R's default error report
	}

	// deal with PROTECT / UNPROTECT
	runprotect(s_protect_counter - m_old_protect_count);
	s_protect_counter = m_old_protect_count;
}

// Puts back what the outermost RdbInitializer changed in the process, except the files the call
// opened, which only that object knows of: kills the kids that still run, releases the shared
// memory and the semaphores, and restores the error handler, the SIGINT and SIGCHLD handlers and
// the umask.
void RdbInitializer::release_process_state()
{
	// if this is a child, do not detach from shared memory and do not deallocate the semaphore:
	// if exception is thrown ~RdbInitializer is called first and then the child might need
	// to write the error into the shared memory
	if (!s_is_kid) {
		reap_abandoned_kids();
		check_kids_state(true);

		if (s_shm_sem != SEM_FAILED) {
			SemLocker sl(s_shm_sem);
			SigBlocker sb;

			// kill all the remaining child processes
			for (vector<LiveStat>::const_iterator ipid = s_running_pids.begin(); ipid != s_running_pids.end(); ++ipid)
				kill(ipid->pid, SIGTERM);
		}

		// After SIGTERM is sent to all the kids, wait till they are reaped. The wait is a poll, not
		// sigsuspend(): a kid that another waitpid() reaps sends no SIGCHLD this loop would see.
		// A kid still alive after 10 s gets SIGKILL; after 30 s the rest are given up on.
		for (int waited_ms = 0;; waited_ms += 10) {
			{
				SigBlocker sb;
				check_kids_state(true);
				if (s_running_pids.empty())
					break;
			}
			if (waited_ms == 10000) {
				for (vector<LiveStat>::const_iterator ipid = s_running_pids.begin(); ipid != s_running_pids.end(); ++ipid)
					kill(ipid->pid, SIGKILL);
			}
			if (waited_ms >= 30000) {
				for (size_t i = 0; i < s_running_pids.size(); ++i)
					s_abandoned_pids.push_back(s_running_pids[i].pid);
				s_running_pids.clear();
				break;
			}
			struct timespec ts = {0, 10 * 1000 * 1000};
			nanosleep(&ts, NULL);  // a SIGCHLD ends it early
		}

		if (s_shm_sem != SEM_FAILED)
			sem_close(s_shm_sem); // semaphore should be already unlinked, only need to close it

		if (s_alloc_suspend_sem != SEM_FAILED) 
			sem_close(s_alloc_suspend_sem);

		if (s_shm != (Shm *)MAP_FAILED)
			munmap(s_shm, s_shm_size);
	}

	TGLException::set_error_handler(s_old_error_handler);

	// Rf_install old signal handlers
	sigaction(SIGINT, &s_old_sigint_act, NULL);
	sigaction(SIGCHLD, &s_old_sigchld_act, NULL);

	umask(s_old_umask);

	// A Ctrl-C that came after the last check_interrupt() of the call: hand it to R, which would
	// otherwise carry on with the next command
	if (!s_is_kid && s_sigint_fired && !s_interrupt_reported) {
		s_sigint_fired = 0;
		raise(SIGINT);
	}
}

bool RdbInitializer::repair_leaked_scope()
{
	if (s_is_kid || (s_ref_count <= 0 && !s_protect_counter))
		return false;

	if (s_ref_count > 0) {
		release_process_state();
		// The next outermost RdbInitializer resets the rest (shared memory pointers, kid
		// bookkeeping) before it uses them.
		s_shm_sem = SEM_FAILED;
		s_alloc_suspend_sem = SEM_FAILED;
		s_shm = (Shm *)MAP_FAILED;
	}
	s_ref_count = 0;
	// Not unprotected here: R reset its protection stack when it longjmp-ed past the scope, so
	// the objects misha counted are no longer on it.
	s_protect_counter = 0;
	return true;
}

string RdbInitializer::get_shm_sem_name()
{
	char buf[100];
	snprintf(buf, sizeof(buf), "misha-shm-%d", (int)getpid());
	return buf;
}

string RdbInitializer::get_alloc_suspend_sem_name()
{
	char buf[100];
	snprintf(buf, sizeof(buf), "misha-alloc-suspend-%d", (int)getpid());
	return buf;
}

bool rdb::can_map_shared_memory(uint64_t size)
{
	void *shm = mmap(NULL, max(size, (uint64_t)1), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
	return shm != MAP_FAILED && !munmap(shm, max(size, (uint64_t)1));
}

void RdbInitializer::prepare4multitasking(uint64_t res_const_size, uint64_t res_var_size, uint64_t max_res_size, uint64_t max_mem_usage, unsigned num_planned_kids, bool res_size_from_ram)
{
	if (num_planned_kids > MAX_KIDS) 
		verror("Too many child processes");

	s_num_planned_kids = num_planned_kids;
	s_kids_iu = NULL;

	if (s_shm_sem == SEM_FAILED) {
		sem_unlink(get_shm_sem_name().c_str()); // remove a semaphore if it was somehow not cleaned from the previous invocation of the lib
		if ((s_shm_sem = sem_open(get_shm_sem_name().c_str(), O_CREAT | O_EXCL, 0644, 1)) == SEM_FAILED)
			verror("sem_open failed: %s", strerror(errno));

		// Open a semaphore and right after that unlink it. The semaphore will be useful up until
		// the last process holding it (i.e. keeping it open) dies.
		sem_unlink(get_shm_sem_name().c_str());
	}

	if (s_alloc_suspend_sem == SEM_FAILED) {
		sem_unlink(get_alloc_suspend_sem_name().c_str()); // remove a semaphore if it was somehow not cleaned from the previous invocation of the lib
		if ((s_alloc_suspend_sem = sem_open(get_alloc_suspend_sem_name().c_str(), O_CREAT | O_EXCL, 0644, 0)) == SEM_FAILED)
			verror("sem_open failed: %s", strerror(errno));

		// Open a semaphore and right after that unlink it. The semaphore will be useful up until
		// the last process holding it (i.e. keeping it open) dies.
		sem_unlink(get_alloc_suspend_sem_name().c_str());
	}

	if (s_shm == (Shm *)MAP_FAILED) {
		s_res_const_size = res_const_size;
		s_res_var_size = res_var_size;
		s_max_res_size = max_res_size;
		s_max_mem_usage = max_mem_usage;
		s_res_size_from_ram = res_size_from_ram;
		s_shm_size = s_max_res_size + sizeof(Shm);

		s_shm = (Shm *)mmap(NULL, s_shm_size, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);

		if (s_shm == (Shm *)MAP_FAILED) {
			if (errno == ENOMEM) 
				verror("Failed to allocate shared memory: %s\n"
					   "Memory usage of the library can be controlled via gmax.data.size option (see options, getOptions).",
					   strerror(errno));
			else
				verror("Failed to allocate shared memory: %s", strerror(errno));
		}

		s_shm->error_msg[0] = '\0';
		s_shm->res_offset = 0;
		s_shm->total_mem_usage = 0;
		s_shm->num_kids_running = num_planned_kids;
		s_shm->num_kids_suspended = 0;
		s_shm->untouchable_kid_idx = 0;

		for (int i = 0; i < MAX_KIDS; ++i) {
			s_shm->is_alive[i] = true;
			s_shm->kid_done[i] = false;
			s_shm->mem_usage[i] = 0;
			s_shm->kid_progress[i] = 0;
			s_shm->kid_res_offset[i] = 0;
			s_shm->kid_res_num_records[i] = 0;
			s_shm->kid_res_capacity[i] = 0;
			s_shm->kid_held[i] = 0;
		}
	}
}

pid_t RdbInitializer::launch_process(bool stagger)
{
	if (s_shm_sem == SEM_FAILED || s_alloc_suspend_sem == SEM_FAILED || s_shm == (Shm *)MAP_FAILED)
		verror("Not prepared for multitasking");

	if (s_kid_index >= MAX_KIDS) 
		verror("Too many child processes");

	check_interrupt();

	{
		SemLocker sl(s_shm_sem);
		if (s_shm->error_msg[0])
			verror("%s", s_shm->error_msg);
	}

	pid_t pid = fork(); 

	if (pid == -1)
		verror("fork failed: %s", strerror(errno));

	if (pid) { // a parent process
		s_running_pids.push_back(LiveStat(pid, s_kid_index));
		s_kid_index++;
	} else {   // a child process
		s_is_kid = true;
		s_kid_eval_depth = s_eval_depth;
		// the first draw of the kid reseeds it (see r_unif_rand)
		s_rng_state_loaded = false;

		sigaction(SIGINT, &s_old_sigint_act, NULL);
		sigaction(SIGCHLD, &s_old_sigchld_act, NULL);

#if defined(__linux__)
		// The kid ends with its parent. The parent may be killed before it can end its kids, for one
		// a worker of parallel::mclapply() that Ctrl-C ends.
		prctl(PR_SET_PDEATHSIG, SIGKILL);
		if (getppid() != s_parent_pid)
			kill(getpid(), SIGKILL);
#endif

		// Reset error option to NULL in child process to prevent issues with
		// error handlers like recover/dump.frames that don't work with redirected stdio
		{
			ParseStatus status;
			SEXP expr = PROTECT(Rf_mkString("options(error = NULL)"));
			SEXP parsed = PROTECT(R_ParseVector(expr, 1, &status, R_NilValue));
			if (status == PARSE_OK && Rf_length(parsed) > 0) {
				int err;
				R_tryEval(VECTOR_ELT(parsed, 0), R_GlobalEnv, &err);
			}
			UNPROTECT(2);
		}

        SEXP r_multitasking_stdout = Rf_GetOption1(Rf_install("gmultitasking_stdout"));

		int devnull;

		if ((devnull = open("/dev/null", O_RDWR)) == -1){
            verror("Failed to open /dev/null");
        }

        if (!Rf_isLogical(r_multitasking_stdout) || !(int)LOGICAL(r_multitasking_stdout)[0]) {
            dup2(devnull, STDOUT_FILENO);
        }

        dup2(devnull, STDIN_FILENO);
        dup2(devnull, STDERR_FILENO);
        close(devnull);

		int64_t delta_mem_usage = get_unique_mem_usage(getpid()) - s_shm->mem_usage[s_kid_index];
		s_shm->mem_usage[s_kid_index] += delta_mem_usage;
		s_shm->total_mem_usage += delta_mem_usage;

		// Stagger the kids' start so they don't all hit cold storage and bulk-allocate
		// at the same instant. Kid k waits (k / (N-1)) of MAX_LAUNCH_STAGGER, so the ramp
		// keeps its shape but the total never exceeds MAX_LAUNCH_STAGGER regardless of
		// the fleet size. Below MAX_LAUNCH_STAGGER / LAUNCH_DELAY kids this is exactly the
		// old LAUNCH_DELAY-per-preceding-kid behaviour. A caller whose kids read no files
		// (stagger = false) has nothing to spread, and its kids start at once.
		int64_t stagger_msec = stagger ? LAUNCH_DELAY * (int64_t)s_kid_index : 0;

		if (stagger && s_num_planned_kids > 1) {
			int64_t full_stagger = LAUNCH_DELAY * (int64_t)(s_num_planned_kids - 1);

			if (full_stagger > MAX_LAUNCH_STAGGER)
				stagger_msec = (MAX_LAUNCH_STAGGER * (int64_t)s_kid_index) / (int64_t)(s_num_planned_kids - 1);
		}

		// s_kid_index keeps counting across successive distribute_task() calls inside one
		// .Call, so clamp rather than trust the ratio.
		stagger_msec = min(stagger_msec, MAX_LAUNCH_STAGGER);

		// sleep in slices so that Ctrl-C stays responsive
		while (stagger_msec > 0) {
			int64_t slice = min(stagger_msec, LAUNCH_DELAY);
			struct timespec req;

			rdb::set_rel_timeout(slice, req);
			nanosleep(&req, NULL);
			check_interrupt();
			stagger_msec -= slice;
		}
	}

	return pid;
}

// Reaps the kids that ended and drops them from s_running_pids. Each kid is waited for by its own
// pid: waitpid(-1) would also take the exit status of a child that R or another package started,
// and its owner could then no longer get it. A kid that someone else reaped (waitpid gives ECHILD)
// is dropped as well, so that no wait loop hangs on it and its pid, which may belong to another
// process by now, is not signaled; its exit status is unknown, which is an error unless errors
// are ignored.
void RdbInitializer::check_kids_state(bool ignore_errors)
{
    for (size_t i = 0; i < s_running_pids.size();) {
        int status;
        pid_t pid = s_running_pids[i].pid;
        pid_t res = waitpid(pid, &status, WNOHANG);
        bool reaped = res == pid;

        if (!reaped && !(res < 0 && errno == ECHILD)) {  // still running
            ++i;
            continue;
        }

        int kid_idx = s_running_pids[i].index;
        s_running_pids[i] = s_running_pids.back();
        s_running_pids.pop_back();

        if (!ignore_errors) {
            // A kid that finished says so in rexit(). Its exit status does not tell: it ends itself
            // with a signal (MISHA_EXIT_SIG) that others send too, and there is no status when
            // someone else reaped it.
            if (!s_shm->kid_done[kid_idx]) {
                // Check if the child wrote an error message to shared memory
                char error_msg_copy[1000];
                bool has_error_msg = false;
                {
                    SemLocker sl(s_shm_sem);
                    if (s_shm->error_msg[0]) {
                        strncpy(error_msg_copy, s_shm->error_msg, sizeof(error_msg_copy) - 1);
                        error_msg_copy[sizeof(error_msg_copy) - 1] = '\0';
                        has_error_msg = true;
                    }
                }
                // Call verror AFTER releasing the semaphore to avoid deadlock
                if (has_error_msg) {
                    verror("%s", error_msg_copy);
                } else if (!reaped) {
                    verror("Child process %d was reaped outside misha, its exit status is unknown", (int)pid);
                } else if (WIFEXITED(status)) {
                    verror("Child process %d exited unexpectedly with status %d (expected signal termination via rexit)",
                           (int)pid, WEXITSTATUS(status));
                } else {
                    verror("Child process %d ended unexpectedly (signal %d)", (int)pid, WTERMSIG(status));
                }
            }
        }

        // choose a new untouchable kid: the one with maximal memory consumption
        if (kid_idx == s_shm->untouchable_kid_idx && s_running_pids.size()) {
            int untouchable_kid_idx = s_running_pids.begin()->index;
            int64_t max_kid_mem_usage = s_shm->mem_usage[untouchable_kid_idx];
            for (vector<LiveStat>::iterator ipid2 = s_running_pids.begin() + 1; ipid2 < s_running_pids.end(); ++ipid2) {
                if (max_kid_mem_usage < s_shm->mem_usage[ipid2->index]) {
                    untouchable_kid_idx = ipid2->index;
                    max_kid_mem_usage = s_shm->mem_usage[untouchable_kid_idx];
                }
            }
            s_shm->untouchable_kid_idx = untouchable_kid_idx;
        }
        s_shm->num_kids_running--;
        s_shm->is_alive[kid_idx] = false;
        s_shm->kid_held[kid_idx] = 0;
    }
}

// Sleeps delay_msec, or until Ctrl-C or the end of a kid. SIGINT and SIGCHLD are let in only by
// pselect(), so that one that came since the caller's checks, just before the sleep, ends it too. A
// signal that another thread of the process takes does not end pselect(): it sleeps in slices.
void RdbInitializer::sleep_until_signal(int64_t delay_msec)
{
	static const int64_t SLICE = 200;
	SigBlocker sb;
	sigset_t unblocked = sb.oldsigset;

	sigdelset(&unblocked, SIGINT);
	sigdelset(&unblocked, SIGCHLD);
	for (; delay_msec > 0 && !s_sigint_fired && !s_sigchld_fired; delay_msec -= SLICE) {
		struct timespec timeout;

		set_rel_timeout(min(delay_msec, SLICE), timeout);
		pselect(0, NULL, NULL, NULL, &timeout, &unblocked);
	}
}

void RdbInitializer::wait_for_kids(rdb::IntervUtils &iu, unsigned num_results)
{
	int64_t delay_msec = LAUNCH_DELAY / 2;
    // bool slept_once = false;

	struct timespec now, last_progress_time, last_delay_change_time;
	int last_progress = -1;
	int64_t last_resident_usage = -1;

	clock_gettime(CLOCK_REALTIME, &now);
	last_progress_time = last_delay_change_time = now;

    while (1) {
        check_interrupt();
        s_sigchld_fired = 0;
        check_kids_state(false);

        {
            SemLocker sl(s_shm_sem);
            if (s_shm->error_msg[0])
                verror("%s", s_shm->error_msg);
        }

        // the memory holds the records of all the results
        iu.verify_kids_memory();

        if (s_res_var_size) {
            const uint64_t res_num_records = get_kids_num_records();
            // The records of num_results results, each limited on its own: the largest holds at
            // least 1 / num_results of them
            iu.verify_max_data_size((res_num_records + num_results - 1) / num_results, "Result");
            // The kids hold these records in memory of their own until they are done: under a cgroup's
            // memory limit they are stopped once the arena cannot take them
            if (s_res_size_from_ram && process_memory_limit() && res_num_records > s_max_res_size / s_res_var_size)
                res_over_ram_error();
        }

        if (s_running_pids.empty()) 
            break;

        sleep_until_signal(delay_msec);

        int64_t total_mem_usage = s_shm->total_mem_usage;
        bool counted;

        int64_t mem_usage = update_kids_mem_usage(counted);

        // Check the memory consumption increase from the last measurement. If the memory limit is going to be
        // breached till the next measurement => increase the monitoring rate. A round that only read the
        // kids' resident sizes watches those instead, compared with the previous such round.
        int64_t delta_mem_usage = counted ? s_shm->total_mem_usage - total_mem_usage :
            (last_resident_usage >= 0 ? mem_usage - last_resident_usage : 0);
        int64_t time2reach_limit = -1;

        last_resident_usage = counted ? -1 : mem_usage;

        if (delta_mem_usage > 0 && (uint64_t)mem_usage <= (uint64_t)s_max_mem_usage)
            time2reach_limit = delay_msec * ((s_max_mem_usage - mem_usage) / delta_mem_usage);

        if (time2reach_limit >= 0 && time2reach_limit < delay_msec) {
            delay_msec = min(MEM_SYNC_DELAY / 2, delay_msec);
            delay_msec = max(delay_msec, time2reach_limit);
            clock_gettime(CLOCK_REALTIME, &last_delay_change_time);
        } else if (delay_msec < REPORT_INTERVAL_DELAY && is_time_elapsed(2 * s_running_pids.size() * delay_msec, last_delay_change_time)) {
            // after (2 * s_running_pids.size() * initial_delay) increase the delay twice, i.e. lower down the frequency update_kids_mem_usage() is called
            // anyway do not drop the delay below what is required for progress reporting
            delay_msec = min(2 * delay_msec, REPORT_INTERVAL_DELAY);
            clock_gettime(CLOCK_REALTIME, &last_delay_change_time);
        }

        if (is_time_elapsed(REPORT_INTERVAL_DELAY, last_progress_time)) {
            // update of progress is atomic => don't use a semaphore
            int progress = 0;

            for (int i = 0; i < get_num_kids(); ++i) 
                progress += s_shm->kid_progress[i];

            progress = progress / get_num_kids();
            if (progress < 100 && progress != last_progress)
                REprintf("%d%%...", progress); 
            else {
                if (last_progress == -1) 
                    REprintf("0%%...");
                else
                    REprintf(".");
            }
            last_progress = progress;
            clock_gettime(CLOCK_REALTIME, &last_progress_time);
        }

        if (!s_shm->num_kids_running || (uint64_t)s_shm->total_mem_usage < (uint64_t)s_max_mem_usage) {
            // wake up suspended processes
            for (uint64_t i = 0; i < s_shm->num_kids_suspended; ++i) 
                sem_post(s_alloc_suspend_sem);
        }
    }

	if (last_progress >= 0) 
		REprintf("100%%\n");
}

// Updates the memory usage of the kids that the limiter compares with gmax.mem.usage and returns
// the amount this round watched: the counted total ("counted" is true) or the kids' resident sizes.
//
// Counting a kid's private memory (get_unique_mem_usage) walks its page tables, at a cost that
// grows with all the memory it maps, including what it shares with R: on mm10, 16 tracks
// genome-wide, about 2 ms per kid, 75 ms per round of 32 kids, so that polling took about half
// a core. A kid's resident size is a cheap upper bound of its count. While the resident sizes of
// the kids together stay within the limit, so do their counts, and the limiter acts on neither:
// the walk is skipped. The counts kept from the last walk are then capped by the resident sizes,
// so the total the kids compare with the limit is within it, as the count would be. Once the
// resident sizes can exceed the limit, every round counts, as before.
int64_t RdbInitializer::update_kids_mem_usage(bool &counted)
{
	// The kernel updates a process's resident counters in batches, up to 64 page faults per
	// thread late, so a kid's resident size may trail its count by a few MB; the margin is
	// generous, as a margin too small would let a count over the limit go unseen.
	static const uint64_t RESIDENT_SLACK = (uint64_t)256 << 20;

	vector<uint64_t> resident(s_running_pids.size());
	uint64_t total_resident = 0;
	bool resident_known = true;

	for (size_t i = 0; i < s_running_pids.size(); ++i) {
		resident[i] = get_resident_mem_usage(s_running_pids[i].pid);
		if (!resident[i]) {
			resident_known = false;
			break;
		}
		resident[i] += RESIDENT_SLACK;
		total_resident += resident[i];
	}

	if (resident_known && !s_running_pids.empty() && total_resident <= s_max_mem_usage) {
		int64_t total_mem_usage = 0;

		for (size_t i = 0; i < s_running_pids.size(); ++i) {
			int64_t &mem_usage = s_shm->mem_usage[s_running_pids[i].index];

			mem_usage = min(mem_usage, (int64_t)resident[i]);
			total_mem_usage += mem_usage;
		}
		s_shm->total_mem_usage = total_mem_usage;
		counted = false;
		return total_resident;
	}

	// Update the memory usage of the kids with precise number.
	// Usually the kids maintain their own usage based on their own rough estimation.
	int64_t total_mem_usage = 0;

	for (vector<LiveStat>::const_iterator ipid = s_running_pids.begin(); ipid != s_running_pids.end(); ++ipid) {
		uint64_t mem_usage = get_unique_mem_usage(ipid->pid);

		if (mem_usage) {
			s_shm->mem_usage[ipid->index] = mem_usage;
//vdebug_print("\t\tUPDATE MEM USAGE OF %d to %ld\n", ipid->index, s_shm->mem_usage[ipid->index]);
			total_mem_usage += mem_usage;
		}
	}

	if (total_mem_usage) 
		s_shm->total_mem_usage = total_mem_usage;

	counted = true;
	return s_shm->total_mem_usage;
}

void RdbInitializer::set_kid_done()
{
	if (s_is_kid && s_shm != (Shm *)MAP_FAILED)
		s_shm->kid_done[s_kid_index] = true;
}

void RdbInitializer::report_kid_write_error()
{
	if (!s_is_kid || !BufferedFile::write_error()[0] || s_shm == (Shm *)MAP_FAILED || s_shm_sem == SEM_FAILED)
		return;

	SemLocker sl(s_shm_sem);
	if (!s_shm->error_msg[0]) {
		strncpy(s_shm->error_msg, BufferedFile::write_error(), sizeof(s_shm->error_msg) - 1);
		s_shm->error_msg[sizeof(s_shm->error_msg) - 1] = '\0';
	}
}

// Both branches end in a function that cannot return - rexit() in the child, Rf_errorcall()
// (declared NORET by R) in the parent - so control never reaches the end of this one.
//
// A child ends only for an error of its own call. The error of a call nested in it - a query that
// R code of the child's scan started (a function source, a track expression) through eval_in_R()
// after the fork - is raised as an R error, as in the parent: the R code that started the query
// can handle it, and what it does not handle comes back to the child's scan through eval_in_R(),
// whose R_tryEval keeps the unwinding inside the child's call (C4). An error outside such an
// evaluation is the child's own, also when the child was forked by a call that is itself nested
// (s_kid_eval_depth): raising it in R would send the child on as if it were the parent.
[[noreturn]] void RdbInitializer::handle_error(const char *msg)
{
	if (is_kid_call()) {
		{
			SemLocker sl(s_shm_sem);
			if (!s_shm->error_msg[0]) { // write an error message only if there were no error messages before
				strncpy(s_shm->error_msg, msg, sizeof(s_shm->error_msg) - 1);
				s_shm->error_msg[sizeof(s_shm->error_msg) - 1] = '\0';
			}
		}
		rexit();
	}

	Rf_errorcall(R_NilValue, "%s", msg);
}

// Part of the error of allocate_res() about a result over half the memory limit
static const char OVER_MEMORY_LIMIT[] = "Note: gmax.data.size allows more than the memory limit";

void RdbInitializer::res_over_ram_error()
{
	// under a memory limit half of it, unless gmax.mem.usage is less: see reruns_in_one_process()
	const uint64_t limit = process_memory_limit();
	if (limit && s_max_mem_usage >= limit / 2)
		verror("Result size exceeded the maximal allowed.\n"
				"Try to bound the scope of the function.\n"
				"%s of this session (%.1f GB), so the result\n"
				"had to fit into half of it.", OVER_MEMORY_LIMIT, limit / 1e9);
	verror("Result size exceeded the maximal allowed.\n"
			"Try to bound the scope of the function.\n"
			"Note: gmax.data.size sets no limit or more than can be mapped, so the result had to fit\n"
			"into half the RAM, at most gmax.mem.usage (see options, getOptions).");
}

bool RdbInitializer::reruns_in_one_process(const char *msg)
{
	return !s_is_kid && strstr(msg, "Result size exceeded the maximal allowed") && !strstr(msg, OVER_MEMORY_LIMIT);
}

unsigned rdb::get_num_planned_kids() { return RdbInitializer::s_num_planned_kids; }

void rdb::set_kids_iu(const IntervUtils *iu) { RdbInitializer::s_kids_iu = iu; }

// update of both is atomic => don't use a semaphore
uint64_t RdbInitializer::get_kids_num_records()
{
	return accumulate(s_shm->kid_res_num_records, s_shm->kid_res_num_records + min(max((int)s_num_planned_kids, s_kid_index + 1), MAX_KIDS), (uint64_t)0);
}

uint64_t RdbInitializer::get_kids_held()
{
	return accumulate(s_shm->kid_held, s_shm->kid_held + min(max((int)s_num_planned_kids, s_kid_index + 1), MAX_KIDS), (uint64_t)0);
}

void RdbInitializer::update_kid_held(uint64_t bytes)
{
	if (s_is_kid)
		s_shm->kid_held[s_kid_index] = bytes;
}

void rdb::free_kid_res(const void *from, const void *to)
{
#ifdef MADV_REMOVE
	const uintptr_t page_size = (uintptr_t)sysconf(_SC_PAGESIZE);
	const uintptr_t first = ((uintptr_t)from + page_size - 1) & ~(page_size - 1), end = (uintptr_t)to & ~(page_size - 1);
	if (end > first)
		madvise((void *)first, end - first, MADV_REMOVE);
#endif
}

void *RdbInitializer::allocate_res(uint64_t res_num_records)
{
	if (!s_is_kid)
		verror("allocate_res() cannot be called by parent process");

	update_res_data_size(res_num_records);

	SemLocker sl(s_shm_sem);
	s_shm->kid_res_offset[s_kid_index] = s_shm->res_offset;

	// Checked before it is added: with a very large limit the size could wrap around
	uint64_t res_size;
	if (__builtin_mul_overflow(res_num_records, s_res_var_size, &res_size) ||
		__builtin_add_overflow(res_size, s_res_const_size, &res_size) ||
		res_size > s_max_res_size - min(s_shm->res_offset, s_max_res_size))
	{
		// the kids' records are more than their function's memory allows (IntervUtils::set_record_bytes)
		if (s_kids_iu)
			s_kids_iu->verify_kids_memory();
		if (s_res_size_from_ram)
			res_over_ram_error();
		verror("Result size exceeded the maximal allowed.\n"
				"Try to bound the scope of the function.\n"
				"Note: the maximum data size is controlled via gmax.data.size option (see options, getOptions).");
	}
	s_shm->res_offset += res_size;

	return &s_shm->res + s_shm->kid_res_offset[s_kid_index];
}

void *RdbInitializer::allocate_res_columns(uint64_t capacity)
{
	void *res = allocate_res(capacity);

	s_shm->kid_res_capacity[s_kid_index] = capacity;
	return res;
}

void RdbInitializer::sigint_handler(int)
{
	s_sigint_fired = 1;

	// Normally this condition should be always true since the kid installs the default handler for SIGINT.
	// However due to race condition the old handler might still be in use.
	if (getpid() == s_parent_pid)
		REprintf("CTL-C!\n");
}

void RdbInitializer::sigchld_handler(int)
{
	s_sigchld_fired = 1;
}

void RdbInitializer::get_open_fds(set<int> &fds)
{
#if defined(__APPLE__)
    // This absolutely irrational code with all those funny reallocations and multiplication by 32 (haeh?) was inherited from here:
    //      https://opensource.apple.com/source/Libc/Libc-825.26/darwin/proc_listpidspath.c.auto.html
    // 
    // It would be much more logical to call proc_pidinfo twice: the first time to get buf size and the second time to get the list
    // of file descriptors. And indeed some internet sources advice to do that. However what is rational does not work and gives some
    // 240 open file descriptors most of them are not vnodes at all. And even some of those who are vnodes, are complete junk. Smells
    // like a memory leak. Probably the multiplication by 32 is really needed.
    //
    // All these problems come from the simple reason there is not manual for proc_pidinfo. Go figure why...
	int	buf_used;
    int fds_size = 0;
    int num_fds;
    unique_ptr<char[]> buf;

	// get list of open file descriptors
	buf_used = proc_pidinfo(getpid(), PROC_PIDLISTFDS, 0, NULL, 0);
	if (buf_used <= 0)
        return;

	while (1) {
		if (buf_used > fds_size) {
			// if we need to allocate [more] space
			while (buf_used > fds_size)
				fds_size += (sizeof(struct proc_fdinfo) * 32);

            buf = unique_ptr<char[]>(new char[fds_size]);
		}

		buf_used = proc_pidinfo(getpid(), PROC_PIDLISTFDS, 0, buf.get(), fds_size);
		if (buf_used <= 0)
            return;

		if ((buf_used + sizeof(struct proc_fdinfo)) >= fds_size) {
			// if not enough room in the buffer for an extra fd
			buf_used = fds_size + sizeof(struct proc_fdinfo);
			continue;
		}

		num_fds = buf_used / sizeof(struct proc_fdinfo);
		break;
	}

    struct proc_fdinfo *fdinfo = (struct proc_fdinfo *)buf.get();
    for (int i = 0; i < num_fds; ++i) {
        if (fdinfo[i].proc_fdtype == PROX_FDTYPE_VNODE)
            fds.insert(fdinfo[i].proc_fd);
    }
#else

#ifdef __sun
    #ifdef __XOPEN_OR_POSIX
        #define _dirfd(dir) (dir->d_fd)
    #else
        #define _dirfd(dir) (dir->dd_fd)
    #endif
#else
    #define _dirfd(dir) dirfd(dir)
#endif

	DIR *dir = opendir("/proc/self/fd");
	struct dirent *dirp;

	fds.clear();
    if (dir) {
    	while ((dirp = readdir(dir))) {
    		char *endptr;
    		int fd = strtol(dirp->d_name, &endptr, 10);
    		if (!*endptr && fd != _dirfd(dir)) // name is a number (it can be also ".", "..", whatever...)
    			fds.insert(fd);
    	}

        closedir(dir);
    }
#endif
}

void RdbInitializer::vdebug_print(const char *fmt, ...)
{
	va_list ap;
	char buf[1000];

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);

	SemLocker sl(s_shm_sem);
	REprintf("%s", buf);
}

void rdb::check_interrupt()
{
	if (RdbInitializer::s_sigint_fired) {
		RdbInitializer::s_interrupt_reported = true;
		TGLError("Command interrupted!");
	}
	monitor_memusage();
}

[[noreturn]] void rdb::rerror(const char *fmt, ...)
{
	va_list ap;
	char buf[1000];

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);

	RdbInitializer::handle_error(buf);
}

[[noreturn]] void rdb::verror(const char *fmt, ...)
{
	va_list ap;
	char buf[1000];

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);

	// Inside a .Call the error has to leave as a C++ exception: an RdbInitializer is alive
	// on the stack, and Rf_errorcall's longjmp would skip its destructor and leave
	// s_ref_count stuck above zero. TGLError() hands the exception to the installed handler
	// and throws it itself if that handler returns, so this branch cannot fall through into
	// the one below.
	if (RdbInitializer::s_ref_count)
		TGLError("%s", buf);

	RdbInitializer::handle_error(buf);
}

bool rdb::is_kid()
{
	return RdbInitializer::is_kid();
}

double rdb::r_unif_rand()
{
	if (!s_rng_state_loaded) {
		LoadRngStateData data;
		data.reseed = RdbInitializer::is_kid();
		data.kid_idx = RdbInitializer::get_kid_idx();
		if (!R_ToplevelExec(load_rng_state_callback, &data))
			verror("Failed to load the state of the random number generator (.Random.seed)");
		s_rng_state_loaded = true;
	}
	return unif_rand();
}

// A fork copies the page tables of the parent's anonymous memory, one entry per page: the
// cost grows with the memory the R session holds in 4 KB pages, and is paid once per kid.
// Memory in 2 MB transparent huge pages costs 512 times fewer entries. Measured on CentOS 7
// (Linux 3.10, whose R heap got no huge pages) with 32 kids, a gsummary over chr1 and chr2 of
// mm10: 0.67 s, 11.5 s with 10 GB held, 28 s with 20 GB, 22-25 s of it in the forks, about
// 0.035 s per GB per kid. On AlmaLinux 8, the same 20 GB in huge pages: 0.68 s.
//
// The warning comes when the forks of this call would take about 4.5 s or more: GB in 4 KB
// pages times kids of 128 or more (4 GB with 32 kids, 8 GB with 16, 32 GB with 4).
//
// The check is cheap on every call: the anonymous resident size comes from /proc/self/statm.
// Only when that alone is large enough does it read how much of it is in huge pages
// (/proc/self/smaps_rollup, or /proc/self/smaps before Linux 4.14, which walk the page tables
// of the session). That is read again only when the anonymous memory has grown or shrunk by a
// quarter since; in between the bytes in 4 KB pages found then (capped by the anonymous size)
// are multiplied by each call's number of kids.
//
// The warning counts as shown once R has raised it: .graise_diagnostics() sets
// .misha$.GFORK_COST_WARNED when it raises a "fork_cost" diagnostic. A call that fails after
// queuing it, in a kid or by an interrupt, has its diagnostics dropped, and the next call that
// forks as many kids warns instead.
//
// MISHA_TEST_FORK_4K_BYTES, an environment variable for the tests, stands in for the memory:
// "A" for A bytes of anonymous memory in 4 KB pages, "A,H" for A bytes of which H are in huge
// pages.
static const double FORK_COST_GB_KIDS = 128;
static bool s_fork_cost_warned = false;
static uint64_t s_fork_cost_checked_anon = 0;
static uint64_t s_fork_cost_small_pages = 0;

void rdb::warn_if_forks_are_slow(SEXP envir, unsigned num_kids)
{
	if (s_fork_cost_warned || RdbInitializer::is_kid() || num_kids < 2)
		return;

	SEXP shown = find_in_misha(envir, ".GFORK_COST_WARNED");
	if (shown != R_UnboundValue && Rf_isLogical(shown) && Rf_length(shown) == 1 && LOGICAL(shown)[0] == TRUE) {
		s_fork_cost_warned = true;
		return;
	}

	const double GB = 1e9;
	const char *test_memory = getenv("MISHA_TEST_FORK_4K_BYTES");
	uint64_t test_anon = 0, test_huge = 0;

	if (test_memory) {
		char *end = NULL;
		test_anon = strtoull(test_memory, &end, 10);
		if (end && *end == ',')
			test_huge = strtoull(end + 1, NULL, 10);
	}

	uint64_t anon = test_memory ? test_anon : get_anon_resident_mem_usage(getpid());

	if (anon / GB * num_kids < FORK_COST_GB_KIDS)
		return;

	if (!s_fork_cost_checked_anon || anon >= s_fork_cost_checked_anon + s_fork_cost_checked_anon / 4 ||
		anon <= s_fork_cost_checked_anon - s_fork_cost_checked_anon / 4)
	{
		uint64_t huge = test_memory ? test_huge : get_anon_huge_pages(getpid());

		s_fork_cost_small_pages = anon > huge ? anon - huge : 0;
		s_fork_cost_checked_anon = anon;
	}

	uint64_t small_pages = min(s_fork_cost_small_pages, anon);

	// once per call: some calls fork more than once
	if (small_pages / GB * num_kids < FORK_COST_GB_KIDS || !once_per_call("fork_cost"))
		return;

	char msg[1000];
	snprintf(msg, sizeof(msg),
			 "This R session holds %.1f GB of memory in 4 KB pages (not in transparent huge pages). "
			 "Each of the %u processes misha starts for this call is a fork of the session, and every fork "
			 "copies the page tables of that memory: this can add seconds, up to tens of seconds, to every "
			 "multitasking call, however small. Lower options(gmax.processes), free large objects (rm(), then "
			 "gc()), or run on a host whose kernel keeps R's memory in transparent huge pages (such as "
			 "RHEL 8 and its clones). This warning is shown once per session.",
			 small_pages / GB, num_kids);
	add_pending_diagnostic(envir, "fork_cost", msg);
}

bool rdb::once_per_call(const char *key)
{
	// A child process either loses its warnings or repeats them once per fork,
	// and the parent has already run the same check before distributing the task.
	if (RdbInitializer::is_kid())
		return false;

	return s_once_per_call_keys.insert(key).second;
}

SEXP rdb::rprotect(SEXP &expr)
{
	if (expr != R_NilValue) {
		RdbInitializer::s_protect_counter++;
		PROTECT(expr); // rchk: protect
		return expr;
	}
	return expr;
}

void rdb::runprotect(int count)
{
	if (RdbInitializer::s_protect_counter < (uint64_t)count)
		Rf_errorcall(R_NilValue, "Number of calls to unprotect exceeds the number of calls to protect\n");
	UNPROTECT(count);
	RdbInitializer::s_protect_counter -= count;
}

unsigned rdb::protect_depth()
{
	return RdbInitializer::s_protect_counter;
}
void rdb::runprotect_to(unsigned depth)
{
	unsigned cur = protect_depth();
	if (cur > depth)
		runprotect((int)(cur - depth));
}
void rdb::runprotect(SEXP &expr)
{
	if (expr != R_NilValue) {
		if (RdbInitializer::s_protect_counter < 1)
			Rf_errorcall(R_NilValue, "Number of calls to unprotect exceeds the number of calls to protect\n");
		UNPROTECT_PTR(expr); // rchk: unprotect:1
		expr = R_NilValue;
		RdbInitializer::s_protect_counter--;
	}
}

void rdb::runprotect(vector<SEXP> &exprs)
{
	for (vector<SEXP>::iterator iexpr = exprs.begin(); iexpr != exprs.end(); ++iexpr)
		runprotect(*iexpr);
}

void rdb::runprotect_all()
{
	if (RdbInitializer::s_protect_counter)
		UNPROTECT(RdbInitializer::s_protect_counter);
	RdbInitializer::s_protect_counter = 0;
}

const char *rdb::get_groot(SEXP envir)
{
    SEXP groot = find_in_misha(envir, "GROOT");
    if (!Rf_isString(groot))
        verror("GROOT variable does not exist");
    return CHAR(STRING_ELT(groot, 0));
}

const char *rdb::get_gwd(SEXP envir)
{
    SEXP gwd = find_in_misha(envir, "GWD");
    if (!Rf_isString(gwd))
        verror("GWD variable does not exist");
    return CHAR(STRING_ELT(gwd, 0));
}

const char *rdb::get_glib_dir(SEXP envir)
{
    SEXP glibdir = find_in_misha(envir, ".GLIBDIR");
    if (!Rf_isString(glibdir))
        verror(".GLIBDIR variable does not exist");
    return CHAR(STRING_ELT(glibdir, 0));
}

// Look up a name in a database mapping (named character vector: name -> db_path).
// Returns db_path/tracks if found, empty string otherwise. When GWD is a subdirectory (gdir.cd()),
// not the tracks/ of GROOT or of a loaded dataset, the session lists the names under GWD
// (.gdb.gwd_db() in R), and the empty string sends the caller there.
static string lookup_db_path(SEXP envir, SEXP db_mapping, const string &name)
{
    if (db_mapping == R_NilValue || Rf_isNull(db_mapping) || db_mapping == R_UnboundValue) {
        return "";
    }

    string gwd(get_gwd(envir));
    bool gwd_is_tracks = gwd == string(get_groot(envir)) + "/tracks";
    SEXP gdatasets = find_in_misha(envir, "GDATASETS");
    if (Rf_isString(gdatasets)) {
        for (int i = 0; i < Rf_length(gdatasets) && !gwd_is_tracks; i++)
            gwd_is_tracks = gwd == string(CHAR(STRING_ELT(gdatasets, i))) + "/tracks";
    }
    if (!gwd_is_tracks)
        return "";

    SEXP names = Rf_getAttrib(db_mapping, R_NamesSymbol);
    if (names == R_NilValue) {
        return "";
    }

    // Find the position of name in the names vector using simple loop
    // This is O(n) but n is typically small (number of tracks in datasets)
    int n = Rf_length(names);
    int pos = -1;
    for (int i = 0; i < n; i++) {
        if (name == CHAR(STRING_ELT(names, i))) {
            pos = i;
            break;
        }
    }

    if (pos < 0 || pos >= Rf_length(db_mapping)) {
        return "";
    }

    if (TYPEOF(db_mapping) == VECSXP) {
        SEXP val = VECTOR_ELT(db_mapping, pos);
        if (Rf_isString(val) && Rf_length(val) > 0)
            return string(CHAR(STRING_ELT(val, 0))) + "/tracks";
    } else if (TYPEOF(db_mapping) == STRSXP) {
        return string(CHAR(STRING_ELT(db_mapping, pos))) + "/tracks";
    }
    return "";
}

string rdb::track2path(SEXP envir, const string &trackname)
{
	string path(trackname);
	for (string::iterator i = path.begin(); i != path.end(); ++i) {
		if (!is_R_var_char(*i))
			verror("Invalid track name %s. Only alphanumeric characters and _ are allowed in the name.", trackname.c_str());
		if (*i == '.')
			*i = '/';
	}

	// PROTECT the dataset mapping across the lookup_db_path call.
	// lookup_db_path calls Rf_getAttrib(R_NamesSymbol) which is typically
	// non-allocating, but pinning the SEXP closes a theoretical GC hole
	// of the same family as the chromkey cache fix.
	SEXP gtrack_dataset = PROTECT(find_in_misha(envir, "GTRACK_DATASET"));
	string db_tracks_dir = lookup_db_path(envir, gtrack_dataset, trackname);
	UNPROTECT(1);
	if (db_tracks_dir.empty()) {
		db_tracks_dir = get_gwd(envir);
	}

	return db_tracks_dir + "/" + path + TRACK_FILE_EXT;
}

string rdb::with_unlisted_hint(const string &msg, const vector<string> &exprs)
{
	SEXP rexprs = PROTECT(Rf_allocVector(STRSXP, exprs.size()));
	for (size_t i = 0; i < exprs.size(); ++i)
		SET_STRING_ELT(rexprs, i, Rf_mkChar(exprs[i].c_str()));
	SEXP pkg = PROTECT(Rf_mkString("misha"));
	SEXP ns = PROTECT(R_FindNamespace(pkg));
	SEXP rmsg = PROTECT(Rf_mkString(msg.c_str()));
	SEXP call = PROTECT(Rf_lang3(Rf_install(".with_unlisted_hint"), rmsg, rexprs));
	int check_error = 0;
	SEXP res = PROTECT(R_tryEvalSilent(call, ns, &check_error));
	string answer(!check_error && Rf_isString(res) && Rf_length(res) == 1 ? CHAR(STRING_ELT(res, 0)) : msg.c_str());
	UNPROTECT(6);
	return answer;
}

string rdb::interv2path(SEXP envir, const string &intervname)
{
	string path(intervname);
	for (string::iterator i = path.begin(); i != path.end(); ++i) {
		if (!is_R_var_char(*i))
			verror("Invalid interval name %s. Only alphanumeric characters and _ are allowed in the name.", intervname.c_str());
		if (*i == '.')
			*i = '/';
	}

	SEXP gintervals_dataset = PROTECT(find_in_misha(envir, "GINTERVALS_DATASET"));
	string db_tracks_dir = lookup_db_path(envir, gintervals_dataset, intervname);
	UNPROTECT(1);
	if (db_tracks_dir.empty()) {
		db_tracks_dir = get_gwd(envir);
	}

	return db_tracks_dir + "/" + path + INTERV_FILE_EXT;
}

string rdb::create_track_dir(SEXP envir, const string &trackname)
{
	// Allow R to redirect the mkdir to a temporary path so creation
	// can be atomic: write into a hidden tmp dir, then rename to final
	// on success. R sets .misha$.create_dir_override and clears it via
	// on.exit. The slot is consumed (cleared) on read so a second
	// create call inside the same wrapper doesn't accidentally reuse it.
	// See R/track-create-atomic.R (Phase 3b).
	string path;
	SEXP misha_env = R_getVar(Rf_install(".misha"), envir, (Rboolean)TRUE);
	if (misha_env != R_NilValue && misha_env != R_UnboundValue &&
	    TYPEOF(misha_env) == ENVSXP) {
		PROTECT(misha_env);
		SEXP override_sym = Rf_install(".create_dir_override");
		SEXP override = R_getVarEx(override_sym, misha_env, (Rboolean)TRUE, R_UnboundValue);
		if (override != R_UnboundValue && override != R_NilValue &&
		    TYPEOF(override) == STRSXP && Rf_length(override) > 0) {
			SEXP elt = STRING_ELT(override, 0);
			if (elt != NA_STRING) {
				path = CHAR(elt);
				// Clear so a subsequent create inside the same R wrapper
				// doesn't accidentally reuse this override.
				Rf_defineVar(override_sym, R_NilValue, misha_env);
			}
		}
		UNPROTECT(1);
	}

	if (path.empty())
		path = track2path(envir, trackname);

	if (mkdir(path.c_str(), 0777))
		verror("Cannot create track at %s: %s", path.c_str(), strerror(errno));

	return path;
}

SEXP rdb::eval_in_R(SEXP parsed_command, SEXP envir)
{
	int check_error;
	SEXP res;
	SEXP err_call;

	{
		RdbInitializer::EvalDepth depth;
		rprotect(res = R_tryEval(parsed_command, envir, &check_error));
	}
	if (check_error)
	{
		// Ctrl-C first: in the parent our own SIGINT handler has already set the flag,
		// and reporting the interrupt is more useful than whatever error message the
		// aborted evaluation happens to have left behind.
		check_interrupt();

		// Get the last error message
		PROTECT(err_call = Rf_lang1(Rf_install("geterrmessage")));
		SEXP err_msg = R_tryEval(err_call, R_GlobalEnv, &check_error);
		UNPROTECT(1);

		const char *error_msg = NULL;

		if (!check_error && TYPEOF(err_msg) == STRSXP && LENGTH(err_msg) > 0 && STRING_ELT(err_msg, 0) != NA_STRING)
		{
			error_msg = CHAR(STRING_ELT(err_msg, 0));
			// Strip "Error: " or "Error : " prefix from geterrmessage() to avoid double "Error:" in output
			if (strncmp(error_msg, "Error : ", 8) == 0)
				error_msg += 8;
			else if (strncmp(error_msg, "Error: ", 7) == 0)
				error_msg += 7;
			else if (strncmp(error_msg, "Error ", 6) == 0)
				error_msg += 6;
			while (*error_msg == ' ' || *error_msg == '\t' || *error_msg == '\n' || *error_msg == '\r')
				++error_msg;
		}

		if (error_msg && *error_msg)
			verror("%s", error_msg);

		// R_tryEval's R_ToplevelExec catches an interrupt as well as an error, and R
		// fills geterrmessage() for every real error - so a failure with nothing to
		// report is the interrupt. This is the multitasking child's case: the fork
		// restores R's own SIGINT handler, so Ctrl-C is delivered there through R and
		// never reaches the flag check_interrupt() reads. Without this the call
		// surfaced as a bare "Error: " and .gcall's interrupt handler never fired.
		verror("Command interrupted!");
	}
	return res;
}

SEXP rdb::run_in_R(const char *command, SEXP envir)
{
    SEXP expr = R_NilValue;
    SEXP parsed_expr = R_NilValue;
	ParseStatus status;

	// Named unprotects: eval_in_R() below leaves its result on the stack (unless the
	// command evaluated to NULL, when it leaves nothing), so "the last two" were the
	// result and the parsed expression - the string was left behind and the value
	// handed back to the caller was no longer protected.
	SEXPCleaner expr_cleaner(expr);
	SEXPCleaner parsed_expr_cleaner(parsed_expr);

    expr = rprotect_ptr(RSaneAllocVector(STRSXP, 1));
	SET_STRING_ELT(expr, 0, Rf_mkChar(command));
    parsed_expr = rprotect_ptr(R_ParseVector(expr, -1, &status, R_NilValue));
	if (status != PARSE_OK)
		verror("Failed to parse expression \"%s\"", command);

	// Stays protected for the rest of the .Call, like every other eval_in_R() result.
    return eval_in_R(VECTOR_ELT(parsed_expr, 0), envir);
}

struct RSaneSerializeData {
	SEXP  rexp;
	FILE *fp;
};

static void RSaneSeserializeCallback(void *_data)
{
	RSaneSerializeData *data = (RSaneSerializeData *)_data;
	struct R_outpstream_st out;
	R_InitFileOutPStream(&out, data->fp, R_pstream_xdr_format, 2, NULL, NULL);
	R_Serialize(data->rexp, &out);
}

void rdb::RSaneSerialize(SEXP rexp, FILE *fp)
{
	RSaneSerializeData data;

	data.rexp = rexp;
	data.fp = fp;
    Rboolean ok = R_ToplevelExec(RSaneSeserializeCallback, &data);
	if (ok == FALSE)
		// We would like to print now the error contained in R_curErrorBuf(), however this error is automatically printed by R_ToplevelExec
		// and there's no way to prevent it without heavy hacking. On the other hand we want to abort the execution on error.
		// Solution: write a different error message. :)
		verror("Execution aborted");
}

void rdb::RSaneSerialize(SEXP rexp, const char *fname)
{
	// RAII guard: fclose runs even if RSaneSerialize() below throws
	std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(fname, "w"), &fclose);

	if (!fp)
		verror("Failed to open file %s: %s", fname, strerror(errno));

	RSaneSerialize(rexp, fp.get());

	// The last buffer is written by fclose(): check it, or a short file passes for a saved one.
	bool write_failed = ferror(fp.get());
	if (fclose(fp.release()) || write_failed)
		verror("Failed to write %s: %s", fname, write_failed ? "write error" : strerror(errno));
}

struct RSaneUnserializeData {
	FILE *fp;
	SEXP  retv;
};

// Deliberately protect-neutral. R_ToplevelExec PROTECTs four objects of its own around the
// callback and UNPROTECTs four afterwards, so anything the callback leaves on the protect
// stack is popped in their place: an rprotect() here did not protect the result past the
// return, it silently unprotected one of R's own saved values instead, and the counts only
// balanced because RSaneUnserialize then popped the one R had leaked. Nothing allocates
// between R_Unserialize returning and the caller receiving the value, and every caller
// protects it immediately - see the contract in rdbutils.h.
static void RSaneUnserializeCallback(void *_data)
{
	RSaneUnserializeData *data = (RSaneUnserializeData *)_data;
	struct R_inpstream_st in;
	R_InitFileInPStream(&in, data->fp, R_pstream_xdr_format, NULL, NULL);
	data->retv = R_Unserialize(&in);
}

SEXP rdb::RSaneUnserialize(FILE *fp)
{
    RSaneUnserializeData data;

    data.fp = fp;
    data.retv = R_NilValue;

    Rboolean ok = R_ToplevelExec(RSaneUnserializeCallback, &data);
	if (ok == FALSE) 
		// We would like to print now the error contained in R_curErrorBuf(), however this error is automatically printed by R_ToplevelExec
		// and there's no way to prevent it without heavy hacking. On the other hand we want to abort the execution on error.
		// Solution: write a different error message. :)
		verror("Execution aborted");
	return data.retv;
}

SEXP rdb::RSaneUnserialize(const char *fname)
{
	// RAII guard: fclose runs even if RSaneUnserialize() below throws
	std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(fname, "r"), &fclose);

	if (!fp)
		verror("Failed to open file %s: %s", fname, strerror(errno));

	return RSaneUnserialize(fp.get());
}

struct RSaneAllocVectorData {
    SEXPTYPE type;
    R_xlen_t len;
    SEXP     retv;
};

static void RSaneAllocVectorCallback(void *_data)
{
	RSaneAllocVectorData *data = (RSaneAllocVectorData *)_data;
    data->retv = Rf_allocVector(data->type, data->len);
}

SEXP rdb::RSaneAllocVector(SEXPTYPE type, R_xlen_t len)
{
    RSaneAllocVectorData data;

    data.type = type;
    data.len = len;
    Rboolean ok = R_ToplevelExec(RSaneAllocVectorCallback, &data);
    if (!ok)
        verror("Allocation failed");
    return data.retv;
}

struct RSaneMkCharData {
    const char *str;
    SEXP        retv;
};

static void RSaneMkCharCallback(void *_data)
{
    RSaneMkCharData *data = (RSaneMkCharData *)_data;
    data->retv = Rf_mkChar(data->str);
}

SEXP rdb::RSaneMkChar(const char *str)
{
    RSaneMkCharData data;

    data.str = str;
    data.retv = R_NilValue;
    Rboolean ok = R_ToplevelExec(RSaneMkCharCallback, &data);
    if (!ok)
        verror("Allocation failed");
    return data.retv;
}

SEXP rdb::get_rvector_col(SEXP v, const char *colname, const char *varname, bool error_if_missing)
{
	SEXP colnames = Rf_getAttrib(v, R_NamesSymbol);

	if (!Rf_isVector(v) ||
		(Rf_length(v) && (!Rf_isString(colnames) || Rf_length(colnames) != Rf_length(v))) ||
		(!Rf_length(v) && !Rf_isNull(colnames)))
		verror("Invalid format of %s", varname);

	int numcols = Rf_isNull(colnames) ? 0 : Rf_length(colnames);

	for (int i = 0; i < numcols; i++) {
		if (!strcmp(CHAR(STRING_ELT(colnames, i)), colname))
			return VECTOR_ELT(v, i);
	}

	if (error_if_missing)
		verror("Invalid format of %s: missing %s column", varname, colname);
	return R_NilValue;
}


// Helper function to check if database is in indexed format
bool rdb::is_db_indexed(SEXP _envir) {
	const char *groot = get_groot(_envir);
	if (!groot || !*groot) {
		return false;
	}

	string seq_dir = string(groot) + "/seq";
	string idx_path = seq_dir + "/genome.idx";
	string seq_path = seq_dir + "/genome.seq";

	struct stat st;
	return (stat(idx_path.c_str(), &st) == 0 && stat(seq_path.c_str(), &st) == 0);
}

extern "C" {

// Internal, deliberately not exported from NAMESPACE. Returns RdbInitializer's two lifetime
// counters as a named integer vector, c(ref_count = ..., protect_count = ...).
//
// C6 - both counters return to their entry values on every exit, error and interrupt
// included - used to be observable from R only by proxy: the regression test for the
// SingleShard fallback asserted on the process umask, because the outermost constructor sets
// umask(07) and only the matching destructor puts the old value back. That works, but it
// tests a side effect rather than the invariant, and it stopped being an honest stand-in once
// 5.11.21 made the umask configurable. This reports the counters themselves.
//
// It takes no RdbInitializer of its own on purpose: one would add its own reference and its
// own protection frame to the very numbers being read, and would report 1 where the caller
// needs to see 0. That also makes the raw PROTECT/UNPROTECT below the correct choice - there
// is no s_protect_counter frame here for rprotect() to unwind.
SEXP C_lifetime_counters()
{
	SEXP counters = PROTECT(Rf_allocVector(INTSXP, 2));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));

	INTEGER(counters)[0] = RdbInitializer::get_ref_count();
	INTEGER(counters)[1] = (int)RdbInitializer::get_protect_count();
	SET_STRING_ELT(names, 0, Rf_mkChar("ref_count"));
	SET_STRING_ELT(names, 1, Rf_mkChar("protect_count"));
	Rf_setAttrib(counters, R_NamesSymbol, names);

	UNPROTECT(2);
	return counters;
}

// The safety net behind C6, called by .gcall() before a misha call made when no other misha call is
// running: TRUE if a scope that ended through a longjmp had left the counters above zero, and its
// state was put back. No RdbInitializer, like C_lifetime_counters.
SEXP C_lifetime_repair()
{
	return Rf_ScalarLogical(RdbInitializer::repair_leaked_scope());
}

// Raises an interrupt that is pending in R: a Ctrl-C that a call handed over as it ended (see
// release_process_state). No C++ object may live here: the interrupt is a longjmp.
SEXP C_check_user_interrupt()
{
	R_CheckUserInterrupt();
	return R_NilValue;
}

// Saves R's generator state to .Random.seed (PutRNGstate()) if a draw of r_unif_rand() loaded it
// and it has not been saved since. Called by .gcall() when a call returns, so that R's next draw
// continues after the numbers the call drew. No RdbInitializer, like C_lifetime_counters: it only
// reads and writes a static.
SEXP C_save_rng_state()
{
	if (s_rng_state_loaded && !RdbInitializer::is_kid()) {
		PutRNGstate();
		s_rng_state_loaded = false;
	}
	return R_NilValue;
}

// Returns the write error BufferedFile recorded (see BufferedFile::write_error), or NULL, and
// leaves `restore` (a string, or NULL for none) in its place. .gcall() takes the outer call's
// error when it starts and puts it back when it ends, so a misha call nested inside another
// (an R function evaluated by a track expression) neither raises nor drops the outer one's.
// No RdbInitializer, like C_lifetime_counters: it only reads and writes a static, and
// allocates only when there is an error to return.
SEXP C_take_write_error(SEXP restore)
{
	SEXP msg = R_NilValue;

	if (BufferedFile::write_error()[0])
		msg = PROTECT(Rf_mkString(BufferedFile::write_error()));
	BufferedFile::set_write_error(Rf_isString(restore) && Rf_length(restore) == 1 ? CHAR(STRING_ELT(restore, 0)) : "");
	if (msg != R_NilValue)
		UNPROTECT(1);
	return msg;
}

// The device and inode of each file in `paths` as "dev:ino" (stat(), so a link gives its target's),
// NA for one that cannot be read. No RdbInitializer: it only calls stat().
SEXP C_gfile_ids(SEXP paths)
{
	R_xlen_t n = Rf_xlength(paths);
	SEXP res = PROTECT(Rf_allocVector(STRSXP, n));
	for (R_xlen_t i = 0; i < n; ++i) {
		struct stat st;
		SEXP p = STRING_ELT(paths, i);
		if (p == NA_STRING || stat(R_ExpandFileName(Rf_translateChar(p)), &st)) {
			SET_STRING_ELT(res, i, NA_STRING);
			continue;
		}
		char buf[64];
		snprintf(buf, sizeof(buf), "%llu:%llu", (unsigned long long)st.st_dev, (unsigned long long)st.st_ino);
		SET_STRING_ELT(res, i, Rf_mkChar(buf));
	}
	UNPROTECT(1);
	return res;
}

// Whether each file in `paths` is a regular file (stat(), so a link gives its target's); NA for
// one that cannot be read. A file that is not regular (a FIFO, a device) is written itself, not
// replaced by a renamed copy.
SEXP C_gfile_is_regular(SEXP paths)
{
	R_xlen_t n = Rf_xlength(paths);
	SEXP res = PROTECT(Rf_allocVector(LGLSXP, n));
	for (R_xlen_t i = 0; i < n; ++i) {
		struct stat st;
		SEXP p = STRING_ELT(paths, i);
		LOGICAL(res)[i] = p == NA_STRING || stat(R_ExpandFileName(Rf_translateChar(p)), &st) ? NA_LOGICAL : (S_ISREG(st.st_mode) != 0);
	}
	UNPROTECT(1);
	return res;
}

// The number of hard links of each file in `paths` (stat(), so a link gives its target's), NA for
// one that cannot be read.
SEXP C_gfile_nlinks(SEXP paths)
{
	R_xlen_t n = Rf_xlength(paths);
	SEXP res = PROTECT(Rf_allocVector(REALSXP, n));
	for (R_xlen_t i = 0; i < n; ++i) {
		struct stat st;
		SEXP p = STRING_ELT(paths, i);
		REAL(res)[i] = p == NA_STRING || stat(R_ExpandFileName(Rf_translateChar(p)), &st) ? NA_REAL : (double)st.st_nlink;
	}
	UNPROTECT(1);
	return res;
}

// Test support: breaks C3 on purpose. An R error raised inside an RdbInitializer scope longjmps
// past ~RdbInitializer and leaves both counters above zero, which is what a test of
// repair_leaked_scope() needs to start from.
SEXP C_test_leak_scope()
{
	RdbInitializer rdb_init;
	rprotect_ptr(RSaneAllocVector(INTSXP, 1));
	Rf_error("misha test: an R error inside an RdbInitializer scope");
	return R_NilValue;
}

// Test support: caps the size of the files this process (and the children it forks) may write,
// so that a write fails exactly where a test needs it to; a negative limit lifts the cap.
// SIGXFSZ is ignored while the cap is set, so an oversized write fails with EFBIG instead of
// killing the process. No RdbInitializer, like C_lifetime_counters: it touches no misha state.
SEXP C_test_file_size_limit(SEXP _limit)
{
	static struct rlimit s_saved;
	static struct sigaction s_saved_act;
	static bool s_capped = false;
	double limit = Rf_asReal(_limit);

	if (limit >= 0) {
		struct sigaction ignore;

		if (!s_capped) {
			getrlimit(RLIMIT_FSIZE, &s_saved);
			memset(&ignore, 0, sizeof(ignore));
			ignore.sa_handler = SIG_IGN;
			sigaction(SIGXFSZ, &ignore, &s_saved_act);
			s_capped = true;
		}
		struct rlimit rl = s_saved;
		rl.rlim_cur = (rlim_t)limit;
		setrlimit(RLIMIT_FSIZE, &rl);
	} else if (s_capped) {
		setrlimit(RLIMIT_FSIZE, &s_saved);
		sigaction(SIGXFSZ, &s_saved_act, NULL);
		s_capped = false;
	}
	return R_NilValue;
}

// Test support: caps the address space of this process at limit bytes, so that an allocation
// a machine with less memory than this one could not make fails here too (overcommit lets a large
// one succeed on a large machine); a negative limit lifts the cap. Returns TRUE if the cap is set.
// No RdbInitializer, like C_test_file_size_limit.
SEXP C_test_address_space_limit(SEXP _limit)
{
	static struct rlimit s_saved;
	static bool s_capped = false;
	double limit = Rf_asReal(_limit);
	bool capped = false;

	if (limit >= 0) {
		if (!s_capped) {
			getrlimit(RLIMIT_AS, &s_saved);
			s_capped = true;
		}
		struct rlimit rl = s_saved;
		rl.rlim_cur = (rlim_t)limit;
		capped = !setrlimit(RLIMIT_AS, &rl);
	} else if (s_capped) {
		setrlimit(RLIMIT_AS, &s_saved);
		s_capped = false;
	}
	return Rf_ScalarLogical(capped);
}

// Test support: TRUE makes the iterators of a 2D track read all the objects of each chromosome pair, FALSE (the
// default) only those around the scope. Returns the previous setting. Forked processes inherit it.
SEXP C_test_2d_whole_pair(SEXP _whole_pair)
{
	return Rf_ScalarLogical(GenomeTrack2D::set_whole_pair(Rf_asLogical(_whole_pair) == TRUE));
}

// Test support: c(calls, bytes), the WILLNEED calls the scans of this process made and the bytes they
// asked for (ReadAhead.h); reset sets both to 0 after reading them. A buffer_bytes of 0 or more sets the
// most one buffer asks for (0: the default). No RdbInitializer, like C_test_file_size_limit.
SEXP C_test_readahead_stats(SEXP _reset, SEXP _buffer_bytes)
{
	double buffer_bytes = Rf_asReal(_buffer_bytes);
	if (buffer_bytes >= 0)
		ReadAhead::set_buffer_bytes((uint64_t)buffer_bytes);
	uint64_t calls = 0, bytes = 0;
	ReadAhead::stats(calls, bytes, Rf_asLogical(_reset) == TRUE);
	SEXP answer = PROTECT(Rf_allocVector(REALSXP, 2));
	REAL(answer)[0] = (double)calls;
	REAL(answer)[1] = (double)bytes;
	UNPROTECT(1);
	return answer;
}

}
