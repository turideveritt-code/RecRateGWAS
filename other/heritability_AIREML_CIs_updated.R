rm(list=ls())

library(gaston)

# Calculate heritability of CO-freq and intra-chromosomal genetic shuffling (r_intra - with and without controlling for CO-freq)

# Calculate heritability based on GRM from LDAK
# Commands for generating GRM:
# plink2 --vcf NC_XXX.vcf.gz --make-bed --vcf-half-call missing --out NC_XXX_queen_phased
# cat Amel_interval.list | xargs -n 1 -P 16 -I {} bash -c "ldak6 --cut-weights {} --bfile {}_queen_phased" (to do ldak6 on multiple chromosomes at the same time,)
# cat Amel_interval.list | xargs -n 1 -P 16 -I {} bash -c "ldak6 --calc-weights-all {} --bfile {}_queen_phased"
# Merge the above together.
# ldak6 --calc-kins-direct LDAKgmat --bfile all_queen_phased --weights weights.short --power -.25 --kinship-raw YES
#####

# import r_intra data, already filtered for quality and recombination outliers
r_intra_init0 <- read.table("drones_GWAS/final_dataset/r_intra_CO_interference/r_intra_per_drone_filt.txt",header=TRUE) #parent  offspring       r_intra colony_id       total_CO

# import observed recomb data
# not filtered, but filtering by combining with r_intra
obs_recomb00 <- read.table("all_chr_all_drones_CO_per_bp_corrected_genome_size2.txt",header=TRUE) #colony	indv	num_CO	indv_same	corrected_genome_bp	CO_per_bp

r_intra <- left_join(r_intra_init,obs_recomb00,by=join_by(offspring==indv)) # contains both r_intra and recomb rate

# To control for CO-freq when analysing r_intra:
# linear regression of r_intra on CO-freq, then take the residuals of that as the r_intra phenotype controlled for CO-freq. 
lm_intra_recomb <- lm(r_intra ~ CO_per_bp, data=r_intra)
r_intra$linreg_residuals <- lm_intra_recomb$residuals

num_drones <- nrow(r_intra)
queen_list <- unique(r_intra$colony_id)
num_queens <- length(queen_list)

# import GRM (queen-level)

grm_table <- read.table("unimputed_data/LDAKgmat.grm.raw",header=FALSE)
grm_queens_all <- read.table("unimputed_data/all_queen_phased.fam",header=FALSE) #colony names corresponding to GRM matrix

rownames(grm_table) <- grm_queens_all$V1 #rownames and colnames for relatedness plot
colnames(grm_table) <- grm_queens_all$V1
grm_table$queens <- grm_queens_all$V1
grm_table$IDX <- 1:nrow(grm_table)

# only include the same colonies in the GRM as in the (already filtered) r_intra table
grm_include <- subset(grm_table,queens %in% queen_list)

grm_table_filt <- grm_table[grm_include$IDX,grm_include$IDX]
grm_matrix <- as.matrix(grm_table_filt)
#heatmap(grm_matrix,Rowv=NA,Colv=NA,scale="none",main="LDAK")

#sort queens in r_intra in same order as in grm_include$queens

r_intra$dummy <- rep(0,nrow(r_intra))
r_intra$IDX <- 1:nrow(r_intra)
for (i in 1:nrow(grm_include)){
  queen_i <- grm_include$queens[i]
  ri_subset <- subset(r_intra,colony_id==queen_i)
  r_intra$dummy[ri_subset$IDX] <- i
}

r_intra_order <- order(r_intra$dummy)

r_intra_sorted <- r_intra[r_intra_order,]
queen_list_sorted <- unique(r_intra_sorted$colony_id)

r_intra_sorted$IDX <- 1:nrow(r_intra_sorted)

########*************

# Create the matrix Z, which relates the drones to the queens
Z <- matrix(data=0,nrow=length(queen_list_sorted),ncol=num_drones)

list_count <- 1
for (i in 1:length(queen_list_sorted)){
  qi <- queen_list_sorted[i]
  colony_subset <- subset(r_intra_sorted,colony_id==qi)
  num_in_qi <- nrow(colony_subset)
  if (num_in_qi>0){
    Z[i,list_count:(list_count+num_in_qi-1)] <- 1
    list_count <- list_count + num_in_qi
  }
}

# Extend the queen-level GRM to one value per drone, so that each queen-value is copied to all the drones in the same colony
GRM_drones <- t(Z) %*% grm_matrix %*% Z
#heatmap(grm_matrix,Rowv=NA,Colv=NA,scale="none",main="GRM queens")
#heatmap(GRM_drones,Rowv=NA,Colv=NA,scale="none",main="GRM drones")

# Create a square matrix relating the drones to the queens
# This represents a permanent environmental effect (i.e. a colony-effect that is not explained by additive genetics)
K_m <- t(Z) %*% Z
#heatmap(K_m,Rowv=NA,Colv=NA,scale="none",main="K_m")

K_list <- list("GRM"=GRM_drones,"Km"=K_m)

# Apply AIREML model and estimate heritability
# qqnorm to scale the phenotype to a Gaussian distribution to avoid numerical problems
aireml_test <- lmm.aireml(Y=qqnorm(r_intra_sorted$CO_per_bp)$x, X=matrix(1,nrow=num_drones), K=K_list, get.P=TRUE) 
h2_aireml <- aireml_test$tau[1]/(aireml_test$tau[1]+aireml_test$tau[2]+aireml_test$sigma2)
# Compare likelihoods of models with and without GRM (does the GRM significantly improve the model?)
# Factor 0.5 because 
# Under the null, the likelihood function can be modelled as a half-Gaussian (positive value) + a point mass at zero (for values that would otherwise be negative). 
# This makes the distribution of the LRT statistic under the null to be a 50/50 mixture of chisq(0) (i.e. a point mass at 0) + chisq(1). 
aireml_nogrm <- lmm.aireml(Y=qqnorm(r_intra_sorted$CO_per_bp)$x, X=matrix(1,nrow=num_drones), K=K_m, get.P=TRUE)
p_lrt_aireml <- 0.5*pchisq((-2)*((aireml_nogrm$logL)-(aireml_test$logL)),1,lower.tail = FALSE)

# Repeat for r_intra
aireml_rintra <- lmm.aireml(Y=qqnorm(r_intra_sorted$r_intra)$x, X=matrix(1,nrow=num_drones), K=K_list, get.P=TRUE) 
h2_aireml_rintra <- aireml_rintra$tau[1]/(aireml_rintra$tau[1]+aireml_rintra$tau[2]+aireml_rintra$sigma2)
aireml_nogrm_rintra <- lmm.aireml(Y=qqnorm(r_intra_sorted$r_intra)$x, X=matrix(1,nrow=num_drones), K=K_m, get.P=TRUE)
p_lrt_aireml_rintra <- 0.5*pchisq((-2)*((aireml_nogrm_rintra$logL)-(aireml_rintra$logL)),1,lower.tail = FALSE)

# Repeat for r_intra when controlling for CO-freq
aireml_rintra_resid <- lmm.aireml(Y=qqnorm(r_intra_sorted$linreg_residuals)$x, X=matrix(1,nrow=num_drones), K=K_list, get.P=TRUE) 
h2_aireml_rintra_resid <- aireml_rintra_resid$tau[1]/(aireml_rintra_resid$tau[1]+aireml_rintra_resid$tau[2]+aireml_rintra_resid$sigma2)
aireml_nogrm_rintra_resid <- lmm.aireml(Y=qqnorm(r_intra_sorted$linreg_residuals)$x, X=matrix(1,nrow=num_drones), K=K_m, get.P=TRUE)
p_lrt_aireml_rintra_resid <- 0.5*pchisq((-2)*((aireml_nogrm_rintra_resid$logL)-(aireml_rintra_resid$logL)),1,lower.tail = FALSE)

############## Estimate confidence intervals based on delta method #######

#********* CO-frequency

PPy <- aireml_test$P %*% aireml_test$Py
GRMPy <- GRM_drones %*% aireml_test$Py
KmPy <- K_m %*% aireml_test$Py
PGRMPy <- aireml_test$P %*% GRMPy
PKmPy <- aireml_test$P %*% KmPy

A_11B <- 0.5 * t(PPy) %*% aireml_test$Py
A_12B <- 0.5 * t(PPy) %*% GRMPy
A_13B <- 0.5 * t(PPy) %*% KmPy
A_22B <- 0.5 * t(PGRMPy) %*% GRMPy
A_23B <- 0.5 * t(PGRMPy) %*% KmPy
A_33B <- 0.5 * t(PKmPy) %*% KmPy

AI_matrix_B <- matrix(c(A_11B,A_12B,A_13B,A_12B,A_22B,A_23B,A_13B,A_23B,A_33B),nrow=3)
cov_matrix_B <- solve(AI_matrix_B)

V_tot <- aireml_test$sigma2 + aireml_test$tau[1] + aireml_test$tau[2]

delta_h_t11 <- (-aireml_test$sigma2)/(V_tot^2)
delta_h_t12 <- (V_tot - aireml_test$tau[1])/(V_tot^2)
delta_h_t13 <- (-aireml_test$tau[2])/(V_tot^2)

delta_h_t1_B <- matrix(c(delta_h_t11,delta_h_t12,delta_h_t13),nrow=1)

var_h_t1_B <- delta_h_t1_B %*% cov_matrix_B %*% t(delta_h_t1_B)

SE_h_t1_B <- sqrt(var_h_t1_B[1,1])

CI_lower_B <- h2_aireml - (1.96*SE_h_t1_B)
CI_upper_B <- h2_aireml + (1.96*SE_h_t1_B)

#*********************** r intra ***********

PPy <- aireml_rintra$P %*% aireml_rintra$Py
GRMPy <- GRM_drones %*% aireml_rintra$Py
KmPy <- K_m %*% aireml_rintra$Py
PGRMPy <- aireml_rintra$P %*% GRMPy
PKmPy <- aireml_rintra$P %*% KmPy

A_11B <- 0.5 * t(PPy) %*% aireml_rintra$Py
A_12B <- 0.5 * t(PPy) %*% GRMPy
A_13B <- 0.5 * t(PPy) %*% KmPy
A_22B <- 0.5 * t(PGRMPy) %*% GRMPy
A_23B <- 0.5 * t(PGRMPy) %*% KmPy
A_33B <- 0.5 * t(PKmPy) %*% KmPy

AI_matrix_rintra <- matrix(c(A_11B,A_12B,A_13B,A_12B,A_22B,A_23B,A_13B,A_23B,A_33B),nrow=3)
cov_matrix_rintra <- solve(AI_matrix_rintra)

V_tot <- aireml_rintra$sigma2 + aireml_rintra$tau[1] + aireml_rintra$tau[2]

delta_h_t11 <- (-aireml_rintra$sigma2)/(V_tot^2)
delta_h_t12 <- (V_tot - aireml_rintra$tau[1])/(V_tot^2)
delta_h_t13 <- (-aireml_rintra$tau[2])/(V_tot^2)

delta_h_t1_rintra <- matrix(c(delta_h_t11,delta_h_t12,delta_h_t13),nrow=1)

var_h_t1_rintra <- delta_h_t1_rintra %*% cov_matrix_rintra %*% t(delta_h_t1_rintra)

SE_h_t1_rintra <- sqrt(var_h_t1_rintra[1,1])

CI_lower_rintra <- h2_aireml_rintra - (1.96*SE_h_t1_rintra)
CI_upper_rintra <- h2_aireml_rintra + (1.96*SE_h_t1_rintra)

###************** r intra control for CO freq *************

PPy <- aireml_rintra_resid$P %*% aireml_rintra_resid$Py
GRMPy <- GRM_drones %*% aireml_rintra_resid$Py
KmPy <- K_m %*% aireml_rintra_resid$Py
PGRMPy <- aireml_rintra_resid$P %*% GRMPy
PKmPy <- aireml_rintra_resid$P %*% KmPy

A_11B <- 0.5 * t(PPy) %*% aireml_rintra_resid$Py
A_12B <- 0.5 * t(PPy) %*% GRMPy
A_13B <- 0.5 * t(PPy) %*% KmPy
A_22B <- 0.5 * t(PGRMPy) %*% GRMPy
A_23B <- 0.5 * t(PGRMPy) %*% KmPy
A_33B <- 0.5 * t(PKmPy) %*% KmPy

AI_matrix_rintra_resid <- matrix(c(A_11B,A_12B,A_13B,A_12B,A_22B,A_23B,A_13B,A_23B,A_33B),nrow=3)
cov_matrix_rintra_resid <- solve(AI_matrix_rintra_resid)

V_tot <- aireml_rintra_resid$sigma2 + aireml_rintra_resid$tau[1] + aireml_rintra_resid$tau[2]

delta_h_t11 <- (-aireml_rintra_resid$sigma2)/(V_tot^2)
delta_h_t12 <- (V_tot - aireml_rintra_resid$tau[1])/(V_tot^2)
delta_h_t13 <- (-aireml_rintra_resid$tau[2])/(V_tot^2)

delta_h_t1_rintra_resid <- matrix(c(delta_h_t11,delta_h_t12,delta_h_t13),nrow=1)

var_h_t1_rintra_resid <- delta_h_t1_rintra_resid %*% cov_matrix_rintra_resid %*% t(delta_h_t1_rintra_resid)

SE_h_t1_rintra_resid <- sqrt(var_h_t1_rintra_resid[1,1])

CI_lower_rintra_resid <- h2_aireml_rintra_resid - (1.96*SE_h_t1_rintra_resid)
CI_upper_rintra_resid <- h2_aireml_rintra_resid + (1.96*SE_h_t1_rintra_resid)


