library(BEDMatrix)
suppressMessages(library(data.table))
suppressMessages(library(ddpcr))
suppressMessages(library(dplyr))
suppressMessages(library(MendelianRandomization))
suppressMessages(library(susieR))
suppressMessages(library(TwoSampleMR))

setwd("MR/")

source("code/MR-support-V1.r")

#############
# Arguments #
#############

# setwd("MR/")
# dataset <- "UKB-PPP-European-processed"
# dataset <- "deCODE-processed"
# reference <- "1000-Genome/1000G.EUR.ALLSNP.QC.nodups.CHR"

# Main function
MRCisTrans <- function(ss.phenotype, dataset, reference) {
    list.protein <- paste0("data/", dataset) %>% dir()

    stash <- matrix(integer(0), nrow = 0, ncol = 10) %>% as.data.frame()
    names(stash) <- c(
        "b_std", "se_std", "p_std", "nsnp_std",
        "b_cor", "se_cor", "p_cor", "nsnp_cor",
        "focus", "protein"
    )

    # Main iteration
    for (i in 1:length(list.protein)) {
        protein <- list.protein[i]

        ss.protein.0 <- paste0("data/", dataset, "/", protein) %>% fread(., data.table = FALSE)
        ss.protein.0 <- ss.protein.0[!duplicated(ss.protein.0$SNP), ]
        rownames(ss.protein.0) <- ss.protein.0$SNP

        for (focus in c("Cis", "Trans", "CisTrans")) {
            if (focus == "Cis") {
                ss.protein <- ss.protein.0[ss.protein.0$CIS, ]
            } else if (focus == "Trans") {
                ss.protein <- ss.protein.0[!(ss.protein.0$CIS), ]
            } else {
                ss.protein <- ss.protein.0
            }

            if (nrow(ss.protein) == 0) {
                next
            }

            # Loop through each locus
            list.loci <- unique(ss.protein$LOCI)

            for (j in 1:length(list.loci)) {
                ss.protein.temp <- ss.protein[ss.protein$LOCI == list.loci[j], ]

                chromosome <- ss.protein.temp$CHR[1]

                # Load reference panel
                quiet({
                    reference.bed <- paste0(reference, chromosome) %>% BEDMatrix(., simple_names = TRUE)
                    reference.bim <- paste0(reference, chromosome, ".bim") %>% fread(., data.table = FALSE)
                    rownames(reference.bim) <- reference.bim$V2
                })

                # Re-arrange data
                snps.common <- intersect(ss.phenotype$SNP, ss.protein.temp$SNP) %>% intersect(., reference.bim$V2)

                ss.protein.temp   <- ss.protein.temp[snps.common, ]
                ss.phenotype.temp <- ss.phenotype[snps.common, ]

                bim.temp <- reference.bim[snps.common, ]
                bed.temp <- reference.bed[, snps.common] %>% PatchUp()

                # Allele-flip the phenotype ss and weight w.r.t. reference panel
                qc.1 <- allele.qc(
                    ss.phenotype.temp$A2,
                    ss.phenotype.temp$A1,
                    bim.temp$V5,
                    bim.temp$V6
                )

                ss.phenotype.temp$BETA[qc.1$flip] <- -1 * ss.phenotype.temp$BETA[qc.1$flip]
                ss.phenotype.temp$MAF[qc.1$flip]  <- 1 - ss.phenotype.temp$MAF[qc.1$flip]
                ss.phenotype.temp$Z[qc.1$flip]    <- -1 * ss.phenotype.temp$Z[qc.1$flip]

                qc.2 <- allele.qc(
                    ss.protein.temp$A1,
                    ss.protein.temp$A2,
                    bim.temp$V5,
                    bim.temp$V6
                )

                ss.protein.temp$BETA[qc.2$flip] <- -1 * ss.protein.temp$BETA[qc.2$flip]
                ss.protein.temp$MAF[qc.2$flip]  <- 1 - ss.protein.temp$MAF[qc.2$flip]

                ss.protein.temp["Z"] <- ss.protein.temp$BETA / ss.protein.temp$SE

                # Keep non-ambiguous SNPs
                keep <- qc.1$keep & qc.2$keep
                if (sum(!keep) > 0) {
                    ss.protein.temp   <- ss.protein.temp[keep, ]
                    ss.phenotype.temp <- ss.phenotype.temp[keep, ]
                    bim.temp <- bim.temp[keep, ]
                    bed.temp <- bed.temp[, keep]
                }

                # Store processed data
                if (j == 1) {
                    ss.phenotype.processed <- ss.phenotype.temp
                    ss.protein.processed   <- ss.protein.temp
                    reference.processed    <- bed.temp
                } else {
                    ss.phenotype.processed <- rbind(ss.phenotype.processed, ss.phenotype.temp)
                    ss.protein.processed   <- rbind(ss.protein.processed, ss.protein.temp)
                    reference.processed    <- cbind(reference.processed, bed.temp)
                }
            }

            ###########
            # Classic #
            ###########

            ivs <- character(0)

            for (j in 1:length(list.loci)) {
                ss.protein.temp <- ss.protein.processed[ss.protein.processed$LOCI == list.loci[j], ]
                if (nrow(ss.protein.temp) > 0) {
                    ivs.temp <- clumping.iv(ss.protein.temp, protein, 0.001)
                }

                ivs <- c(ivs, ivs.temp)
            }

            temp <- ss.protein.processed[ivs, , drop = FALSE]
            temp <- temp[temp$P < 5e-8, , drop = FALSE]
            iv.used <- rownames(temp)

            if (length(iv.used) == 0) {
                stdMR <- c(NA, NA, NA, 0)
                names(stdMR) <- c("b", "se", "pval", "nsnp")
            } else if (length(iv.used) == 1) {
                exp    <- ss.protein.processed[iv.used, , drop = FALSE]
                out    <- ss.phenotype.processed[iv.used, , drop = FALSE]
                b_exp  <- exp$BETA
                b_out  <- out$BETA
                se_exp <- exp$SE
                se_out <- out$SE

                stdMR <- unlist(mr_wald_ratio(b_exp, b_out, se_exp, se_out))
            } else {
                exp    <- ss.protein.processed[iv.used, , drop = FALSE]
                out    <- ss.phenotype.processed[iv.used, , drop = FALSE]
                b_exp  <- exp$BETA
                b_out  <- out$BETA
                se_exp <- exp$SE
                se_out <- out$SE

                stdMR <- unlist(TwoSampleMR::mr_ivw(b_exp, b_out, se_exp, se_out))
            }
            stdMR <- stdMR[1:4]

            #########
            # SuSiE #
            #########

            ivs <- character(0)

            for (j in 1:length(list.loci)) {
                ss.protein.temp <- ss.protein.processed[ss.protein.processed$LOCI == list.loci[j], ]
                if (nrow(ss.protein.temp) > 0) {
                    ivs.temp <- clumping.iv(ss.protein.temp, protein, 0.2)
                }

                ivs <- c(ivs, ivs.temp)
            }

            bed.temp <- scale(reference.processed[, ivs])
            LD <- t(bed.temp) %*% bed.temp / (nrow(bed.temp) - 1)
            LD <- (LD + t(LD)) / 2

            ss.protein.temp <- ss.protein.processed[ivs, ]

            # First SuSiE
            temp <- susie_rss(
                z = ss.protein.temp$Z,
                R = LD,
                n = median(ss.protein.temp$N),
                min_abs_corr = 0.1,
                L = 10,
                max_iter = 1000
            )

            # Sequential SuSiE
            if (length(temp$sets$cs) == 10) {
                count.0 <- 10
                L.max   <- 10 + 1

                repeat{
                    temp <- susie_rss(
                        z = ss.protein.temp$Z,
                        R = LD,
                        n = median(ss.protein.temp$N),
                        min_abs_corr = 0.1,
                        L = L.max,
                        max_iter = 1000
                    )
                    count.current <- length(temp$sets$cs)

                    if (count.current > count.0) {
                        count.0 <- count.current
                        L.max   <- L.max + 1
                    } else {
                        break
                    }
                }
            }

            iv.SuSiE <- (unlist(temp$sets$cs))
            temp <- ss.protein.temp[iv.SuSiE, , drop = FALSE]
            temp <- temp[(temp$BETA / temp$SE) ^ 2 >= 15, , drop = FALSE]
            iv.used <- rownames(temp)

            names(ss.protein.processed)[names(ss.protein.processed) == "POS"] <- "POS.38"

            if (length(iv.used) == 0) {
                corMR <- c(NA, NA, NA, 0)
                names(corMR) <- c("b", "se", "pval", "nsnp")
            } else {
                # Harmonize two datasets
                exp_dat <- ss.protein.processed[iv.used, , drop = FALSE]
                map_matrix <- data.frame(
                    old_name = c("CHR", "POS.38", "A1", "A2", "N", "MAF", "BETA", "SE", "P"),
                    new_name = c("chr", "position.exposure", "effect_allele.exposure", "other_allele.exposure", "samplesize.exposure", "eaf.exposure", "beta.exposure", "se.exposure", "pval.exposure")
                )
                mapping_list <- setNames(as.list(map_matrix$old_name), map_matrix$new_name)
                exp_dat <- exp_dat %>% rename(!!!mapping_list)
                exp_dat$exposure <- "protein"
                exp_dat$id.exposure <- "id.protein"

                map_matrix <- data.frame(
                    old_name = c("CHROMOSOME", "A2", "A1", "N", "MAF", "BETA", "SE", "P"),
                    new_name = c("chr", "effect_allele.outcome", "other_allele.outcome", "samplesize.outcome", "eaf.outcome", "beta.outcome", "se.outcome", "pval.outcome")
                )
                mapping_list <- setNames(as.list(map_matrix$old_name), map_matrix$new_name)
                out_dat <- ss.phenotype.processed[iv.used, , drop = FALSE]
                out_dat <- out_dat %>% rename(!!!mapping_list)
                out_dat$outcome <- "outcome"
                out_dat$id.outcome <- "id.outcome"

                quiet({
                    dat <- harmonise_data(
                        exposure_dat = exp_dat,
                        outcome_dat = out_dat
                    )
                })

                dat <- steiger_filtering(dat)

                iv.used <- dat$SNP
            }

            if (length(iv.used) == 0) {
                corMR <- c(NA, NA, NA, 0)
                names(corMR) <- c("b", "se", "pval", "nsnp")
            } else if (length(iv.used) == 1) {
                exp    <- ss.protein.processed[iv.used, , drop = FALSE]
                out    <- ss.phenotype.processed[iv.used, , drop = FALSE]
                b_exp  <- exp$BETA
                b_out  <- out$BETA
                se_exp <- exp$SE
                se_out <- out$SE

                corMR <- unlist(mr_wald_ratio(b_exp, b_out, se_exp, se_out))
            } else {
                exp    <- ss.protein.processed[iv.used, , drop = FALSE]
                out    <- ss.phenotype.processed[iv.used, , drop = FALSE]
                b_exp  <- exp$BETA
                b_out  <- out$BETA
                se_exp <- exp$SE
                se_out <- out$SE

                cor.iv <- cor(reference.processed[, iv.used])

                mrcor <- MendelianRandomization::mr_ivw(MendelianRandomization::mr_input(b_exp, se_exp, b_out, se_out, corr = cor.iv))
                corMR <- c(mrcor$Estimate, mrcor$StdError, mrcor$Pvalue, length(iv.used))
                names(corMR) <- c("b", "se", "pval", "nsnp")
            }
            corMR <- corMR[1:4]

            stash[nrow(stash) + 1, ] <- c(stdMR, corMR, focus, protein)
        }
        
        # Clean up
        paste0("rm -f temp/*", protein, "*") %>% system()
    }

    return(stash)
}
