
rm(list=ls())

# Compute GWAS phenotypes: empirical-Bayes colony means of recomb rate
# lme4, no GRM, colony as random effect factor 

library(lme4)

# Read data and remove samples with bad quality (listed in file excluded_samp.txt) and remove outliers
recomb_data00 <- read.table("all_chr_all_drones_CO_per_bp_corrected_genome_size2.txt",header=TRUE) #colony	indv	num_CO	indv_same	corrected_genome_bp	CO_per_bp
to_exclude <- read.table("excluded_samp.txt",sep="\t",header=TRUE) #colony  indv    nig_id  incl_excl       reason_excl
recomb_data0 <- subset(recomb_data00,!(indv %in% to_exclude$indv))
recomb_data <- subset(recomb_data0,num_CO<100) # remove outliers
num_drones <- nrow(recomb_data)

recomb_data$CO_per_Mbp <- recomb_data$CO_per_bp*(10^6) #scale to avoid numerical issues with small numbers
recomb_data$colony_fact <- as.factor(recomb_data$colony) #needs to be a factor in the lmer function

queens_list <- unique(recomb_data$colony)

nogrm_lme4 <- lmer(CO_per_Mbp ~ (1 | colony_fact),data=recomb_data,REML=TRUE) # seems to put the colonies in a new order

test_ranef <- ranef(nogrm_lme4) #extract the empirical-Bayes colony means from the lmer-results

# Make a nice table for plotting and comparison
queen_table_colony_means <- data.frame("colony"=queens_list,"EmpBay_ranef"=rep(0,length(queens_list)), "CO_Mbp_mean"=rep(0,length(queens_list)))

for (i in 1:nrow(queen_table_colony_means)){
  qi <- queen_table_colony_means$colony[i]
  queen_table_colony_means$EmpBay_ranef[i] <- test_ranef$colony_fact[qi,]
  temp_subset <- subset(recomb_data,colony==qi)
  queen_table_colony_means$CO_Mbp_mean[i] <- mean(temp_subset$CO_per_Mbp,na.rm=TRUE)
}

plot(queen_table_colony_means$EmpBay_ranef,queen_table_colony_means$CO_Mbp_mean,type="p",pch=20)

#write.table(queen_table_colony_means,file="GWAS_phenotypes_ranef.txt",sep="\t",quote=FALSE,append=FALSE,row.names = TRUE,col.names=FALSE)
