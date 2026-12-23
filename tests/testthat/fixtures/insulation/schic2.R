# gtrack.2d.gen_insu_prof and gtrack.2d.gen_insu_track of map3c/TG3C/analyzeHiC.r (lines 239-295) of
# https://github.com/tanaylab/schic2, only their layout changed by styler
gtrack.2d.gen_insu_prof <- function(track_nm, scale, res, min_diag_d = 1000, ignore_below = 0) {
    # extract - using an iter on

    iter_1d <- giterator.intervals(intervals = ALLGENOME[[1]], iterator = res)

    iter_2d <- gintervals.2d(
        chroms1 = iter_1d$chrom,
        starts1 = iter_1d$start,
        ends1 = iter_1d$end,
        chroms2 = iter_1d$chrom,
        starts2 = iter_1d$start,
        ends2 = iter_1d$end
    )


    if (length(gvtrack.ls("obs_big")) == 1) {
        gvtrack.rm("obs_big")
    }
    if (length(gvtrack.ls("obs_ins")) == 1) {
        gvtrack.rm("obs_ins")
    }
    gvtrack.create("obs_big", track_nm, "weighted.sum")
    gvtrack.create("obs_ins", track_nm, "weighted.sum")
    gvtrack.iterator.2d("obs_big",
        eshift1 = scale, sshift1 = -scale,
        eshift2 = scale, sshift2 = -scale
    )
    gvtrack.iterator.2d("obs_ins",
        eshift1 = 0, sshift1 = -scale,
        eshift2 = scale, sshift2 = 0
    )

    message("will iter on ", dim(iter_2d)[1])
    ins <- gextract("obs_big", "obs_ins",
        gintervals.2d.all(),
        iterator = iter_2d, band = c(-scale * 2, -ignore_below)
    )
    if (min_diag_d > ignore_below) {
        ins_diag <- gextract("obs_big", "obs_ins",
            gintervals.2d.all(),
            iterator = iter_2d, band = c(-min_diag_d, -ignore_below)
        )

        ins$obs_big <- ins$obs_big - ins_diag$obs_big
        ins$obs_ins <- ins$obs_ins - ins_diag$obs_ins
    }

    message("will retrun ins with ", dim(ins)[1], " rows")

    return(ins)
}
gtrack.2d.gen_insu_track <- function(track_nm, scale, res, min_diag_d = 1000, new_track, description = "", ignore_below = 0) {
    k_reg <- 10
    prof <- gtrack.2d.gen_insu_prof(track_nm, scale, res, min_diag_d, ignore_below = ignore_below)
    message("names ", paste(names(prof), collapse = ","))
    names(prof)[1] <- "chrom"
    names(prof)[2] <- "start"
    names(prof)[3] <- "end"

    gtrack.create_sparse(track = new_track, prof[, c(1, 2, 3)], log2(prof$obs_ins / (prof$obs_big + k_reg)), description = description)
}
