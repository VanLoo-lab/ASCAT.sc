getAS_CNA <- function(res,
                      path_to_phases,
                      list_ac_counts_paths,
                      purs,
                      ploidies,
                      chrstring="chr",
                      projectname="project",
                      outdir="./",
                      betabinom=FALSE,
                      mc.cores=1,
                      maxTumourPhi=5,
                      steps=NULL,
                      snp_bb_min_spacing=1000L,
                      snp_bb_include_chrX=FALSE)
{
    if (betabinom && is.null(steps)) steps <- 5L
    if (snp_bb_min_spacing < 1) stop("snp_bb_min_spacing must be positive")
    suppressPackageStartupMessages(require(GenomicRanges))
    suppressPackageStartupMessages(require(data.table))
    getNANBfromTot <- function(baf,tot,purity, retNa=TRUE)
    {
        Cobs <- purity*tot+(1-purity)*2
        Nb <- round((baf*Cobs-(1-purity))/purity)
        Na <- round(tot-Nb)
        Na. <- pmax(Na, Nb)
        Nb. <- pmin(Na, Nb)
        if(retNa) return(Na.)
        return(Nb.)
    }
    .searchGrid  <-  function (baf,
                              logr,
                              sizes,
                              purs=seq(.90,.99,.01),
                              ploidies=seq(2,6,.01))
    {
        getNANB <- function(baf,logr,purity,ploidy)
        {
            K <- (2^logr*ploidy-2*(1-purity))/purity
            Na <- (1-purity-baf*(2-2*purity)-(purity*baf-purity)*K)/purity
            Nb <- K-Na
            list(Na=Na,Nb=Nb)
        }

        errors <- function(baf, logr, sizes, purity, ploidy)
        {
            if (getTumourPhi(ploidy, purity) > maxTumourPhi)
                return(Inf)
            nanb <- getNANB(baf,logr,purity,ploidy)
            ssize <- sum(sizes)
            sum(((nanb$Na-round(nanb$Na))^2+(nanb$Nb-round(nanb$Nb))^2)*(sizes/ssize))
        }

        ggprofile <- function(baf, logr, purity, ploidy)
        {
            nanb <- getNANB(baf,logr,purity,ploidy)
        }
        errs <- t(sapply(purs,function(rho)
            sapply(ploidies,function(psi)
                errors(baf=baf,
                       logr=logr,
                       sizes,
                       purity=rho,ploidy=psi))))
        rownames(errs) <- purs
        colnames(errs) <- ploidies
        purs <- as.numeric(rownames(errs))
        ploidies <- as.numeric(colnames(errs))
        mins <- arrayInd(which.min(errs), dim(errs))
        purity <- purs[mins[1]]
        ploidy <- ploidies[mins[2]]
        return(list(purity=purity,
                    ploidy=ploidy,
                    profile=ggprofile(baf,logr,purity,ploidy),
                    errs=errs))
    }

    readPhases <- function(phasing_paths)
    {
        phasing <- lapply(phasing_paths, function(x) {
            tryCatch({
                cmd_str <- if(grepl("\\.gz$", x, ignore.case=TRUE)) paste0("zgrep -v '^##' ", x) else paste0("grep -v '^##' ", x)
                df <- as.data.frame(data.table::fread(cmd=cmd_str))
                if(ncol(df) > 0 && grepl("CHROM", colnames(df)[1], ignore.case=TRUE)) colnames(df)[1] <- "#CHROM"
                df
            }, error = function(e) {
                tryCatch({
                    as.data.frame(data.table::fread(x, skip="#CHROM"))
                }, error = function(e2) {
                    as.data.frame(data.table::fread(x))
                })
            })
        })
        phases <- lapply(phasing,function(x)
        {
            if(ncol(x) >= 10 && !("REF" %in% colnames(x))) {
                colnames(x)[4] <- "REF"
                colnames(x)[5] <- "ALT"
            }
            if(ncol(x) < 10) return(list(chr=integer(0), pos=integer(0), phases1=integer(0), phases2=integer(0)))
            x <- x[grep("0\\|1|1\\|0",x[, 10]), , drop=FALSE]
            if(nrow(x) == 0) return(list(chr=integer(0), pos=integer(0), phases1=integer(0), phases2=integer(0)))
            phase <- gsub("(.*)\\|(.*)","\\1",x[,10])
            phases1 <- x[,"REF"]
            phases1[phase=="1"] <- x[phase=="1","ALT"]
            phases2 <- x[,"ALT"]
            phases2[phases2==phases1] <- x[phases2==phases1,"REF"]
            list(chr=x[,1],
                 pos=x[,2],
                 phases1=phases1,
                 phases2=phases2)
        })
        phasesall <- do.call("rbind",lapply(phases,function(x) data.frame(chr=x[[1]],
                                                                          pos=x[[2]],
                                                                          phase1=x[[3]],
                                                                          phase2=x[[4]])))
    }

    getPhasedInfo <- function(ac, phasing)
    {
        ac[,1] <- gsub("chr","",ac[,1])
        phasing[,1] <- gsub("chr","",phasing[,1])
        ac.. <- merge(ac, phasing,by.x=c("#CHR","POS"), by.y=c("chr","pos"))
        nmsPH1 <- ac..[,"phase1"]
        nmsPH2 <- ac..[,"phase2"]
        letters <- c("A","C","G","T")
        letters_index <- sapply(paste0("Count_",letters),function(x) which(colnames(ac..)%in%x))
        names(letters_index) <-letters
        ind1 <- letters_index[nmsPH1]
        ind2 <- letters_index[nmsPH2]
        ind1 <- cbind(seq_along(ind1), ind1)
        ind2 <- cbind(seq_along(ind2), ind2)
        df <- data.frame(chr=ac..[,1],
                         pos=ac..[,2],
                         counts1=as.numeric(as.character(ac..[ind1])),
                         counts2=as.numeric(as.character(ac..[ind2])))
        df <- df[rowSums(df[,3:4])>0,]
        df
    }

    getHet <- function(snp1,snp2)
    {
        gr1 <- GRanges(gsub("chr","",snp1[,1]),
                       IRanges(snp1[,2],snp1[,2]))
        gr2 <- GRanges(gsub("chr","",snp2[,1]),
                       IRanges(snp2[,2],snp2[,2]))
        ovs <- findOverlaps(gr1,gr2)
        snp1[queryHits(ovs),]
    }

    getAC <- function(ac_counts_paths, phases)
    {
        ## ##############################
        acs <- do.call("rbind",lapply(ac_counts_paths,function(dd)
        {
            gc()
            ok <- getHet(as.data.frame(data.table::fread(dd)),phases)
        }))
    }

    fitBinom.1dist <- function(counts, depths, steps=NULL, maxdepth=1000)
    {
        if(is.null(steps))
            steps <- if(length(counts)%/%3>10) 5 else 3
        nonas <- !is.na(counts) & !is.na(depths)
        counts <- counts[nonas]
        depths <- depths[nonas]
        haploblocks <- cut(1:length(counts),pmax(length(counts)%/%steps,2))
        if(length(counts)<10) haploblocks <- rep(1,length(counts))
        lcounts <- split(counts,haploblocks)
        ldepths <- split(depths,haploblocks)
        lcounts <- lapply(1:length(lcounts), function(x) if(rnorm(1)<0) ldepths[[x]]-lcounts[[x]] else lcounts[[x]])
        counts <- sapply(lcounts,sum)
        depths <- sapply(ldepths,sum)
        counts[depths>maxdepth] <- round(counts[depths>maxdepth]/depths[depths>maxdepth]*maxdepth)
        depths[depths>maxdepth] <- maxdepth
        values <- seq(.5,0.999,0.001)
        llh <- sapply(values, function(x)
        {
            ll1 <- dbinom(counts, size=depths, prob=x, log=TRUE)
            ll2 <- dbinom(counts, size=depths, prob=1-x, log=TRUE)
            m <- pmax(ll1, ll2)
            sum(m + log(exp(ll1 - m) + exp(ll2 - m)))
        })
        llh <- llh-max(llh)
        normalised <- exp(llh)/sum(exp(llh))
        ##baf <- sum(values*normalised)
        baf <- values[which.max(llh)]
        cs <- cumsum(normalised)
        q95 <- values[c(which(cs>.05)[1],which(cs>.95)[1])]
        c(q95[1],baf,q95[2])
    }
    fitBinom.1dist.noswitch <- function(counts, depths)
    {
        nonas <- !is.na(counts) & !is.na(depths)
        counts <- counts[nonas]
        depths <- depths[nonas]
        values <- seq(0,1,0.001)
        llh <- sapply(values,function(x)
        {
            sum(dbinom(counts,size=depths,prob=x, log=T))
        })
        llh <- llh-max(llh)
        normalised <- exp(llh)/sum(exp(llh))
        ##baf <- sum(values*normalised)
        baf <- values[which.max(llh)]
        cs <- cumsum(normalised)
        q95 <- values[c(which(cs>.05)[1],which(cs>.95)[1])]
        c(q95[1],baf,q95[2])
    }

    is_distant_enough <- function(positions, distance=1000)
    {
        ##ord <- order(positions,decreasing=F)
        ##psort <- positions[ord]
        ##keep <- c(T,diff(psort)>distance)
        ##return(keep[order(ord,decreasing=F)])
        spositions <- sort(positions)
        keep <- numeric(0)
        prev_kept <- -Inf
        for (pos in spositions)
        {
            if (pos - prev_kept >= distance)
            {
                keep <- c(keep, pos)
                prev_kept <- pos
            }
        }
        positions%in%keep
    }
    snp_bb_logadd <- function(a,b) {
        m <- pmax(a,b)
        m + log(exp(a-m) + exp(b-m))
    }
    snp_bb_pmf <- function(k,n,p,rho) {
        if (rho < 1e-8) return(stats::dbinom(k,n,p,log=TRUE))
        alpha <- p*(1-rho)/rho
        beta <- (1-p)*(1-rho)/rho
        lchoose(n,k) + lbeta(k+alpha,n-k+beta) - lbeta(alpha,beta)
    }
    snp_bb_seg_ll <- function(seg,p,rho) {
        a <- snp_bb_pmf(seg$k,seg$n,p,rho)
        b <- snp_bb_pmf(seg$k,seg$n,1-p,rho)
        aa <- rowsum(a,seg$block,reorder=FALSE)[,1]
        bb <- rowsum(b,seg$block,reorder=FALSE)[,1]
        sum(snp_bb_logadd(aa,bb) - log(2))
    }
    snp_bb_fit_one <- function(seg,rho) {
        stats::optimize(function(p) -snp_bb_seg_ll(seg,p,rho),
                        c(0.5,0.999),tol=1e-5)$minimum
    }
    snp_bb_fit_cell <- function(segments,max_iterations=10L,rho_upper=0.4) {
        idx <- which(!vapply(segments,is.null,logical(1)))
        if(length(idx) < 2L) return(list(rho=NA_real_,baf=rep(NA_real_,length(segments)),converged=FALSE,iterations=0L))
        rho <- 0.05
        converged <- FALSE
        for(iter in seq_len(max_iterations)) {
            ps <- vapply(idx,function(j) snp_bb_fit_one(segments[[j]],rho),numeric(1))
            updated <- stats::optimize(function(r) -sum(vapply(seq_along(idx),
                function(i) snp_bb_seg_ll(segments[[idx[i]]],ps[i],r),numeric(1))),
                interval=c(1e-6,rho_upper),tol=1e-4)$minimum
            if(abs(updated-rho) < 1e-4) {rho <- updated;converged <- TRUE;break}
            rho <- updated
        }
        if(!converged) warning("SNP beta-binomial rho did not converge within max_iterations")
        baf <- rep(NA_real_,length(segments))
        baf[idx] <- vapply(idx,function(j) snp_bb_fit_one(segments[[j]],rho),numeric(1))
        list(rho=rho,baf=baf,converged=converged,iterations=iter)
    }
    snp_bb_make_seg <- function(d,steps) {
        d <- d[order(as.numeric(d[,2])),,drop=FALSE]
        k <- as.numeric(d[,3]); n <- as.numeric(d[,3])+as.numeric(d[,4])
        valid <- is.finite(k) & is.finite(n) & n>0 & k>=0 & k<=n
        k <- k[valid]; n <- n[valid]
        if(length(k)<10L) return(NULL)
        blocks <- as.integer(cut(seq_along(k),breaks=max(length(k)%/%steps,2L)))
        list(k=k,n=n,block=blocks,n_snps=length(k))
    }
    getProfile <- function(df,
                           prof,
                           purity,
                           ploidy,
                           purs,
                           ploidies,
                           betabinom=FALSE,
                           steps=NULL,
                           snp_bb_min_spacing=1000L,
                           snp_bb_include_chrX=FALSE)
    {
        nprof <- data.frame(chr=as.character(prof[,"chromosome"]),
                            startpos=as.numeric(prof[,"start"]),
                            endpos=as.numeric(prof[,"end"]),
                            total_copy_number=as.numeric(prof[,"total_copy_number"]),
                            total_copy_number_logr=as.numeric(prof[,"total_copy_number_logr"]),
                            logr=as.numeric(prof[,"logr"]),
                            logr.sd=as.numeric(prof[,"logr.sd"]),
                            fitted=as.numeric(prof[,"total_copy_number"]),
                            q05=as.numeric(NA),
                            BAF=as.numeric(NA),
                            q95=as.numeric(NA),
                            q05_noswitch=as.numeric(NA),
                            BAF_noswitch=as.numeric(NA),
                            q95_noswitch=as.numeric(NA),
                            stringsAsFactors=F)
        if(betabinom) {
            nprof$BAF_beta_bin <- NA_real_
            nprof$rho_beta_bin <- NA_real_
            nprof$n_snps_beta_bin <- NA_integer_
            snp_bb_segments <- vector("list",nrow(nprof))
        }
        nprof[nprof[,1]=="chr23",1] <- "chrX"
        nprof[nprof[,1]=="23",1] <- "X"
        nprof[nprof[,1]=="chr24",1] <- "chrY"
        nprof[nprof[,1]=="24",1] <- "Y"
        grseg <- GRanges(gsub("chr","",nprof[,"chr"]),
                         IRanges(as.numeric(nprof[,"startpos"]),
                                 as.numeric(nprof[,"endpos"])))
        grsnp <- GRanges(gsub("chr","",df[,1]),
                         IRanges(df[,2],
                                 df[,2]))
        ovs <- findOverlaps(grseg,
                            grsnp)
        qH <- queryHits(ovs)
        sH <- subjectHits(ovs)
        df[,3] <- as.numeric(as.character(df[,3]))
        df[,4] <- as.numeric(as.character(df[,4]))
        for(i in unique(qH))
        {
            inds <- 1:nrow(df)%in%sH[qH==i]
            inds[inds] <- inds[inds] & is_distant_enough(df[inds,2])
            if(betabinom) {
                bb_inds <- 1:nrow(df)%in%sH[qH==i]
                bb_inds[bb_inds] <- bb_inds[bb_inds] & is_distant_enough(df[bb_inds,2], distance=snp_bb_min_spacing)
                chromosome <- sub("^chr","",as.character(nprof$chr[i]),ignore.case=TRUE)
                if(chromosome %in% as.character(1:22) || (snp_bb_include_chrX && chromosome=="X")) {
                    snp_bb_segments[i] <- list(snp_bb_make_seg(df[bb_inds,,drop=FALSE],steps))
                    if(!is.null(snp_bb_segments[[i]]))
                        nprof$n_snps_beta_bin[i] <- snp_bb_segments[[i]]$n_snps
                }
            }
            if(sum(inds)>1)
            {
                nprof[i,c("q05","BAF","q95")] <- fitBinom.1dist(df[inds, 3],
                                                                rowSums(df[inds, c(3,4)]),
                                                                steps=steps)
                nprof[i,c("q05_noswitch","BAF_noswitch","q95_noswitch")] <- fitBinom.1dist.noswitch(df[inds, 3],
                                                                                                    rowSums(df[inds, c(3,4)]))
            }
        }
        if(betabinom) {
            bb_fit <- snp_bb_fit_cell(snp_bb_segments)
            nprof$BAF_beta_bin <- bb_fit$baf
            nprof$rho_beta_bin <- bb_fit$rho
            nprof$nA_best_overdispersion <- round(nprof$total_copy_number * nprof$BAF_beta_bin)
            nprof$nB_best_overdispersion <- round(nprof$total_copy_number - nprof$nA_best_overdispersion)
        }
        nona <- !is.na(nprof[,"BAF"])
        sG <- .searchGrid(as.numeric(nprof[nona,"BAF"]),
                         as.numeric(nprof[nona,"logr"]),
                         as.numeric(nprof[nona,"endpos"])-as.numeric(nprof[nona,"startpos"]),
                         purs=purs,
                         ploidies=ploidies)
        sG.fixed <- .searchGrid(nprof[nona,"BAF"],
                               nprof[nona,"logr"],
                               nprof[nona,"endpos"]-nprof[nona,"startpos"],
                               purs=purity,
                               ploidies=ploidy)
        exceptNA <- function(vec,nona)
        {
            newvec <- rep(NA,length(nona))
            newvec[nona] <- vec
            newvec
        }
        nprof[,"ntot_free"] <- transform_bulk2tumour(nprof[,"logr"],sG$purity,sG$ploidy)
        nprof[,"ntot_fixed"] <- transform_bulk2tumour(nprof[,"logr"],sG.fixed$purity,sG.fixed$ploidy)
        list(nprof.free=cbind(nprof,
                              nA=getNANBfromTot(baf=nprof[,"BAF"], tot=nprof[,"fitted"], purity=purity),
                              nB=getNANBfromTot(baf=nprof[,"BAF"], tot=nprof[,"fitted"], purity=purity, retNa=FALSE),
                              nA_sc_raw=exceptNA(sG$profile$Nb,nona),
                              nB_sc_raw=exceptNA(sG$profile$Na,nona),
                              nA_sc=exceptNA(round(sG$profile$Nb),nona),
                              nB_sc=exceptNA(round(sG$profile$Na),nona)),
             purity.free=sG$purity,
             ploidy.free=sG$ploidy,
             nprof.fixed=cbind(nprof,
                               nA=getNANBfromTot(baf=nprof[,"BAF"], tot=nprof[,"fitted"], purity=purity),
                               nB=getNANBfromTot(baf=nprof[,"BAF"], tot=nprof[,"fitted"], purity=purity, retNa=FALSE),
                               nA_sc_raw=exceptNA(sG.fixed$profile$Nb,nona),
                               nB_sc_raw=exceptNA(sG.fixed$profile$Na,nona),
                               nA_sc=exceptNA(round(sG.fixed$profile$Nb),nona),
                               nB_sc=exceptNA(round(sG.fixed$profile$Na),nona)),
             purity.fixed=sG.fixed$purity,
             ploidy.fixed=sG.fixed$ploidy,
             beta_bin_fit=if(betabinom) list(rho=bb_fit$rho,
                                              converged=bb_fit$converged,
                                              iterations=bb_fit$iterations) else NULL)
        }

    getAS_CNA_sample <- function(track,
                                 profile,
                                 ac_counts_paths,
                                 purs,
                                 ploidies,
                                 purity,
                                 ploidy,
                                 phases=NULL,
                                 path_to_phases=NULL,
                                 steps=NULL,
                                 betabinom=FALSE,
                                 snp_bb_min_spacing=1000L,
                                 snp_bb_include_chrX=FALSE)
    {
        if(is.null(phases))
            phases <- readPhases(path_to_phases)
        ac <- getAC(ac_counts_paths, phases)
        ac.ph <- getPhasedInfo(ac, phases)
        prof <- getProfile(ac.ph,
                           prof=profile,
                           steps=steps,
                           purity=purity,
                           ploidy=ploidy,
                           purs=purs,
                           ploidies=ploidies,
                           betabinom=betabinom,
                           snp_bb_min_spacing=snp_bb_min_spacing,
                           snp_bb_include_chrX=snp_bb_include_chrX)
        prof
    }


    phases <- NULL
    if(length(path_to_phases)==1)
    {
        print("## read-in Phases")
        phases <- readPhases(path_to_phases[[1]])
    }

    # Convert purs/ploidies to list
    if(!is.list(purs))
    {
        purs <- lapply(1:length(res$allTracks.processed), function(x) purs)
        ploidies <- lapply(1:length(res$allTracks.processed), function(x) ploidies)
    }

    print("## derive Allele-specific Profiles")
    res$allProfiles_AS <- parallel::mclapply(1:length(res$allTracks.processed), function(x)
    {
        cat(".")
        ## use the auto-refitted solution + profile when the refit succeeded for this
        ## cell; otherwise fall back to the original fit. Purity/ploidy live in the
        ## *solution* list, the profile is the segment table from getProfile().
        is_ok <- function(o) !is.null(o) && !inherits(o, "try-error")
        sol_refit  <- if(x <= length(res$allSolutions.refitted.auto)) res$allSolutions.refitted.auto[[x]] else NULL
        prof_refit <- if(x <= length(res$allProfiles.refitted.auto)) res$allProfiles.refitted.auto[[x]] else NULL
        use_refit <- is_ok(sol_refit) && is_ok(prof_refit) &&
            !is.null(sol_refit$purity) && !is.null(sol_refit$ploidy)
        sol_to_use     <- if(use_refit) sol_refit else res$allSolutions[[x]]
        profile_to_use <- if(use_refit) prof_refit else res$allProfiles[[x]]
        if(!is_ok(profile_to_use) || !is_ok(sol_to_use)) return(NULL)

        ac_p <- if(length(list_ac_counts_paths)==1) list_ac_counts_paths[[1]] else list_ac_counts_paths[[x]]
        ph_p <- if(length(path_to_phases)==1) path_to_phases[[1]] else path_to_phases[[x]]

        if(!all(file.exists(ac_p)) || (!is.null(ph_p) && !all(file.exists(ph_p)))) {
            warning(paste("Missing allele count or phasing files for cell", x, "- skipping AS CNA for this cell."))
            return(NULL)
        }

        getAS_CNA_sample(track=res$allTracks.processed[[x]],
                         profile=profile_to_use,
                         ac_counts_paths=ac_p,
                         phases=phases,
                         purity=sol_to_use$purity,
                         ploidy=sol_to_use$ploidy,
                         purs=purs[[x]],
                         ploidies=ploidies[[x]],
                         path_to_phases=ph_p,
                         steps=steps,
                         betabinom=betabinom,
                         snp_bb_min_spacing=snp_bb_min_spacing,
                         snp_bb_include_chrX=snp_bb_include_chrX)
    },mc.cores=mc.cores)
    print("## write to disk and plot Allele-specific Profiles")
    pdf(paste0(outdir,"/all_as_cna_profiles_",projectname,".pdf"),width=15,height=5)
    tnull <- lapply(1:length(res$allProfiles_AS), function(x)
    {
        if(is.null(res$allProfiles_AS[[x]]) || inherits(res$allProfiles_AS[[x]], "try-error")) return(NULL)
        try({
            plot_AS_profile(res$allProfiles_AS[[x]]$nprof.fixed)
            title(paste0(names(res$allTracks)[x]," - bam",x) ,cex=.5)
        })
        try({
            write.table(res$allProfiles_AS[[x]]$nprof.fixed,
                        sep="\t",col.names=T,row.names=F,quote=F,
                        file=paste0(outdir,"/as_cna_profile_",names(res$allTracks)[x],"_bam",x,".txt"))
        })
    })
    dev.off()
    res
}
