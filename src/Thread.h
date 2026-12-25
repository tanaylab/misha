#ifndef __THREAD_H_INCLUDED__
#define __THREAD_H_INCLUDED__

#include <errno.h>
#include <pthread.h>
#include <semaphore.h>

struct MutexLocker {
	MutexLocker(pthread_mutex_t &mutex) : m_mutex(&mutex) { pthread_mutex_lock(m_mutex); }
	~MutexLocker() { pthread_mutex_unlock(m_mutex); }

	pthread_mutex_t *m_mutex;
};

struct SemLocker {
	SemLocker(sem_t *sem) : m_sem(sem) {
		while (sem_wait(m_sem) < 0 && errno == EINTR)	// a signal whose handler was installed without SA_RESTART
			;
	}
	~SemLocker() { sem_post(m_sem); }

	sem_t *m_sem;
};

#endif

