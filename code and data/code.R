# Core analyses for the PAH pot experiment (Figures 2-5 and Figures S1-S15).
library(vegan)
library(dplyr)
library(MicrobiomeStat)
source("functions.r")

read <- function(file,...) read.csv(file,check.names=FALSE,na.strings=c("","NA"),
                                   fileEncoding="UTF-8",...)
pah <- read("PAHs.csv")
soil <- read("Soil_taxa.csv")
species <- read("Soil_species.csv")
ko <- read("KO_TPM.csv")
ann <- read("Functional_sets.csv")
mag <- read("MAG_TPM.csv")
inventory <- read("MAG_KO.csv")
genes <- read("Gene_annotations.csv",colClasses=c(Prodigal_partial="character"))
root <- read("Root_untargeted.csv")
nematodes <- read("Nematodes.csv")
traits <- read("Traits.csv")

groups <- c("LB","LR","MB","MR","HB","HR")
samples <- unlist(lapply(groups,paste0,1:6))
meta <- traits[match(samples,traits$Sample),]
meta$Group <- factor(meta$Group,groups)
meta$Dose <- factor(meta$Dose,c("L","M","H"))
meta$Plant <- as.numeric(meta$Plant=="R")-.5
contrasts(meta$Dose) <- cbind(MvsL=c(-1/3,2/3,-1/3),HvsL=c(-1/3,-1/3,2/3))
rownames(meta) <- samples
root_samples <- samples[meta$Plant>0]
root_group <- droplevels(meta[root_samples,"Group"])
sets <- split(ann$KO,factor(ann$Set,levels=paste0("F",1:8)))
stopifnot(identical(meta$Sample,samples),all(table(meta$Group)==6))

#### 1. PAH removal and planting effects (Fig. 2, Fig. S1, Tables S1 and S4)
compounds <- c("Phe","Ant","Flu","Pyr","BaA","Chr","BaP","BghiP")
pah$Sample <- factor(pah$Sample,samples)
pah$PAH <- factor(pah$PAH,compounds)
pah_matrix <- function(v) as.matrix(xtabs(reformulate(c("Sample","PAH"),v),pah))
initial <- pah_matrix("Initial_mg_kg")
residual <- pah_matrix("Residual_mg_kg")
loss <- pah_matrix("Removal_percent")
hpcd <- pah_matrix("HPCD_mg_kg")
hpcd_percent <- pah_matrix("HPCD_percent")
heavier <- compounds %in% c("BaP","BghiP")
ring_rates <- cbind(Lower=rowSums((initial*loss)[,!heavier])/rowSums(initial[,!heavier]),
                    Higher=rowSums((initial*loss)[,heavier])/rowSums(initial[,heavier]))
pah_metrics <- cbind(Removal=rowSums(initial*loss)/rowSums(initial),
                      Loss_mg_kg=rowSums(initial*loss)/100,
                      HPCD_percent=100*rowSums(hpcd)/rowSums(residual),ring_rates)
rate <- pah_metrics[,"Removal"]
pah_group_means <- group_means(pah_metrics,meta$Group)
pah_monomer_means <- group_means(loss,meta$Group)
pah_hpcd_means <- group_means(hpcd_percent,meta$Group)
pah_group_tests <- welch_groups(pah_metrics[,c("Removal","HPCD_percent")],meta$Group)
pah_monomer_gains <- within_dose(loss,meta,exact=TRUE) %>%
  group_by(Dose) %>% mutate(P_Holm=p.adjust(P,"holm")) %>% ungroup()
pah_ring_gains <- within_dose(ring_rates,meta)
pah_mass_gains <- within_dose(pah_metrics[,"Loss_mg_kg",drop=FALSE],meta)
pah_factorial <- lm(rate~Plant*Dose,meta)
pah_interaction <- anova(pah_factorial)
weights <- setNames(lapply(levels(meta$Dose),function(d) {
  setNames(c(-1,1),paste0(d,c("B","R")))
}),levels(meta$Dose))
pah_total_gains <- t(sapply(weights,function(w) ordinary_contrast(rate,meta$Group,w)))
pah_gain_differences <- rbind(
  M_L=ordinary_contrast(rate,meta$Group,c(weights$M,-weights$L)),
  M_H=ordinary_contrast(rate,meta$Group,c(weights$M,-weights$H)))
pah_ring_difference <- welch_contrast(ring_rates[,"Higher"]-ring_rates[,"Lower"],
                                      meta$Group,c(weights$H,-weights$M))
pah_mass_difference <- welch_contrast(pah_metrics[,"Loss_mg_kg"],meta$Group,
                                      c(weights$H,-weights$M))
high <- meta$Dose=="H"
pah_high_ring_p <- exact_difference((ring_rates[,"Higher"]-ring_rates[,"Lower"])[high],
                                    meta$Plant[high]>0)

#### 2. Soil communities, root exudates and nematodes (Fig. 3, Tables S5-S6)
sample_matrix <- function(d) {
  x <- as.matrix(d[match(samples,d$Sample),-(1:2)])
  rownames(x) <- samples
  x
}
genus_x <- sample_matrix(soil)
species_x <- sample_matrix(species)
ko_x <- sample_matrix(ko)
soil_dist <- vegdist(decostand(genus_x,"total"),"bray")
ko_dist <- vegdist(decostand(ko_x,"total"),"bray")
soil_pcoa <- wcmdscale(soil_dist,k=2,eig=TRUE,add="lingoes")
ko_pcoa <- wcmdscale(ko_dist,k=2,eig=TRUE,add="lingoes")
soil_tests <- permanova_tests(soil_dist,meta$Group,TRUE)
ko_tests <- permanova_tests(ko_dist,meta$Group,TRUE)
alpha <- cbind(Chao1=estimateR(species_x)["S.chao1",],
               Shannon=diversity(species_x,index="shannon"))
alpha_tests <- welch_groups(alpha,meta$Group)

root_x <- t(as.matrix(root[,root_samples]))
colnames(root_x) <- root$Feature_ID
root_pca <- prcomp(root_x,center=TRUE,scale.=TRUE)
root_tests <- permanova_tests(dist(scale(root_x)),root_group)

nematodes$Sample <- factor(nematodes$Sample,samples)
nematodes$Guild <- factor(nematodes$Guild,c("Ba","Fu","OP","He"))
nem_genus <- as.matrix(xtabs(Density_per_100g_DW~Sample+Genus,nematodes))
guild <- as.matrix(xtabs(Density_per_100g_DW~Sample+Guild,nematodes))
nem <- cbind(Total=rowSums(guild),guild)
nematode_means <- group_means(nem,meta$Group)
nematode_relative <- group_means(guild/rowSums(guild)*100,meta$Group)
nematode_gains <- within_dose(log2(nem+1),meta,exact=TRUE)
F_stat <- function(y,g) {
  m <- tapply(y,g,mean)
  sum(table(g)*(m-mean(y))^2)/(length(m)-1)/
    (sum((y-m[as.character(g)])^2)/(length(y)-length(m)))
}
nematode_total_test <- permutation_test(log2(nem[,"Total"]+1),meta$Group,
                                        F_stat,9999,20261124)
nematode_total_pairs <- pairwise_exact(log2(nem[,"Total"]+1),meta$Group)
soil_traits <- as.matrix(meta[,c("SWC","pH","TOC","TN","EPS_poly","EPS_prot","EPS")])
plant_traits <- as.matrix(meta[root_samples,c("Height_cm","Leaf_fresh_g","Root_fresh_g")])
soil_trait_tests <- welch_groups(soil_traits,meta$Group)
plant_trait_tests <- welch_groups(plant_traits,root_group)

#### 3. Aromatic-transformation genes and MAGs (Fig. 4, Figs. S2-S9)
target_ko <- ko_x[,ann$KO]
set_tpm <- sapply(sets,function(k) rowSums(target_ko[,k,drop=FALSE]))
set_tests <- welch_groups(log2(set_tpm),meta$Group)
set_effects <- factorial_effects(log2(set_tpm),meta)
ko_effects <- factorial_effects(log2_positive(target_ko),meta)
ko_group_z <- t(scale(log2_positive(t(group_means(target_ko,meta$Group)))))

mag_x <- t(as.matrix(mag[,samples]))
colnames(mag_x) <- mag$MAG
mag_rel <- mag_x/rowSums(mag_x)
inv <- as.matrix(inventory[match(mag$MAG,inventory$MAG),ann$KO])
rownames(inv) <- mag$MAG
copies <- set_copies(inv,sets)
carriers <- copies>0
carrier_counts <- colSums(carriers)
carrier_share <- 100*mag_rel%*%carriers
carrier_logratio <- log2(carrier_share/(100-carrier_share))
carrier_effects <- factorial_effects(carrier_logratio,meta) %>% mutate(OR=2^Log2_fold)
carrier_tests <- welch_groups(carrier_logratio,meta$Group)
mag_means <- group_means(mag_x,meta$Group)
mag_z <- t(scale(t(log10(mag_means+1))))
mag_z[!is.finite(mag_z)] <- 0
n_ko <- rowSums(inv>0)
mean_tpm <- colMeans(mag_x)
eligible <- which(n_ko>0)
id_order <- as.integer(sub("MAG","",mag$MAG))
by_ko <- eligible[order(-n_ko[eligible],-mean_tpm[eligible],id_order[eligible])]
by_abundance <- eligible[order(-mean_tpm[eligible],-n_ko[eligible],id_order[eligible])]
representative_MAGs <- mag$MAG[unique(c(head(by_ko,6),head(by_abundance,6)))]

# LinDA uses relative TPM from the entire MAG catalogue; raw P values.
linda_fit <- linda(t(mag_rel),meta.dat=meta,formula="~Plant*Dose",
                   feature.dat.type="proportion",prev.filter=0,mean.abund.filter=0,
                   max.abund.filter=0,is.winsor=FALSE,p.adj.method="none",
                   alpha=.05,verbose=FALSE)
term_map <- c(Plant="Plant",DoseMvsL="M-L",DoseHvsL="H-L",
              "Plant:DoseMvsL"="Plant x M-L","Plant:DoseHvsL"="Plant x H-L")
linda_results <- bind_rows(lapply(names(term_map),function(k) {
  z <- linda_fit$output[[k]]
  data.frame(MAG=rownames(z),Term=term_map[[k]],Log2_fold=z$log2FoldChange,
             SE=z$lfcSE,P=z$pvalue,row.names=NULL)
}))
linda_results <- left_join(expand.grid(MAG=mag$MAG,Term=unname(term_map)),
                           linda_results,by=c("MAG","Term"))

# Between-treatment Bray-Curtis decomposition with pot-label permutations.
comparisons <- list("L: R-B"=c("LB","LR"),"M: R-B"=c("MB","MR"),
                    "H: R-B"=c("HB","HR"),"B: M-L"=c("LB","MB"),
                    "B: H-L"=c("LB","HB"),"R: M-L"=c("LR","MR"),
                    "R: H-L"=c("LR","HR"))
pair <- combn(12,2)
set.seed(20261120)
carrier_composition <- bind_rows(lapply(names(comparisons),function(k) {
  use <- meta$Group %in% comparisons[[k]]
  g <- meta$Group[use]
  observed <- g[pair[1,]]!=g[pair[2,]]
  perms <- replicate(9999,sample(rep(c(FALSE,TRUE),each=6)))
  between <- perms[pair[1,],,drop=FALSE]!=perms[pair[2,],,drop=FALSE]
  bind_rows(lapply(names(sets),function(s) {
    z <- bray_components(mag_rel[use,carriers[,s],drop=FALSE],pair)
    mean_d <- colMeans(z[observed,,drop=FALSE])
    null <- t(between)%*%z/36
    p <- (1+colSums(sweep(null,2,mean_d-1e-12,">=")))/10000
    data.frame(Contrast=k,Set=s,Component=names(mean_d),Value=mean_d,P=p)
  }))
})) %>% group_by(Contrast,Component) %>% mutate(Q=p.adjust(P,"BH")) %>% ungroup()

# KO coverage, complete CDS and same-contig coverage for the three modules.
complete <- genes[genes$CDS_complete & genes$KO %in% ann$KO,]
intact <- as.matrix(table(factor(complete$MAG,levels=mag$MAG),
                          factor(complete$KO,levels=ann$KO)))
dimnames(intact) <- dimnames(inv)
annotated_modules <- module_coverage(inv)
intact_modules <- module_coverage(intact)
contig_inventory <- as.matrix(table(complete$Contig,factor(complete$KO,levels=ann$KO)))
contig_modules <- module_coverage(contig_inventory)
contig_MAG <- complete$MAG[match(rownames(contig_modules),complete$Contig)]
same_contig <- matrix(FALSE,nrow(inv),3,dimnames=dimnames(intact_modules))
p <- rowsum(1*contig_modules,contig_MAG)
same_contig[rownames(p),] <- p>0
entry <- cbind(Ortho=inv[,"K03381"],Meta=rowSums(inv[,c("K00446","K07104")]))
complete_entry <- cbind(Ortho=intact[,"K03381"],
                         Meta=rowSums(intact[,c("K00446","K07104")]))
branch_modules <- intact_modules[,c("M00568","M00569")]
branch_screen <- cbind(entry,Complete_ortho=complete_entry[,1],
                       Complete_meta=complete_entry[,2],annotated_modules,
                       setNames(as.data.frame(intact_modules),paste0("Intact_",colnames(intact_modules))),
                       setNames(as.data.frame(same_contig),paste0("Contig_",colnames(same_contig))))
branch_counts <- rbind(Any=colSums(entry>0),Complete_entry=colSums(complete_entry>0),
                       Complete_module=colSums(branch_modules),
                       Same_contig=colSums(same_contig[,c("M00568","M00569")]))
branch_share <- sapply(1:2,function(j) {
  w <- sweep(mag_x,2,complete_entry[,j],"*")
  100*rowSums(w[,branch_modules[,j],drop=FALSE])/rowSums(w)
})
colnames(branch_share) <- c("Ortho","Meta")
branch_ratio <- target_ko[,"K03381"]/rowSums(target_ko[,c("K00446","K07104")])
wB <- c(MB=1,LB=-.5,HB=-.5)
wR <- c(MR=1,LR=-.5,HR=-.5)
branch_contrasts <- rbind(B=welch_contrast(log2(branch_ratio),meta$Group,wB),
                           R=welch_contrast(log2(branch_ratio),meta$Group,wR),
                           Ortho=welch_contrast(branch_share[,1],meta$Group,c(wB,wR)/2),
                           Meta=welch_contrast(branch_share[,2],meta$Group,c(wB,wR)/2))
ben_cat <- cbind(Ben=rowSums(inv[,c("K05549","K05550","K05784","K05783")]>0),
                 Cat=rowSums(inv[,c("K03381","K01856","K03464")]>0))
ben_cat_counts <- table(factor(ben_cat[,1],0:4),factor(ben_cat[,2],0:3))
candidates <- rownames(inv)[intact_modules[,"M00551"] & intact_modules[,"M00568"]]
gene_neighbourhoods <- genes[!is.na(genes$Region),]

mag18 <- mag_x[,"MAG18"]
ranks <- rank(mag18)
ties <- table(mag18)
tie_correction <- 1-sum(ties^3-ties)/(length(mag18)^3-length(mag18))
H_stat <- function(r,g) (12/(length(r)*(length(r)+1))*
  sum(table(g)*tapply(r,g,mean)^2)-3*(length(r)+1))/tie_correction
mag18_test <- permutation_test(ranks,meta$Group,H_stat,9999,20261125)
mag18_pairs <- pairwise_exact(mag18,meta$Group,ranked=TRUE) %>%
  mutate(P_Holm=p.adjust(P,"holm"))

#### 4. Exudate, nematode and soil associations (Fig. 5, Figs. S12-S13)
dem <- root$DEM_LM | root$DEM_LH | root$DEM_MH
aromatic_classes <- c("Benzoic acids and derivatives","Hydroxycinnamic acids and derivatives",
                       "Benzenediols","Methoxyphenols")
connection <- ifelse(is.na(root$InChIKey)|nchar(root$InChIKey)<14,
                     root$Feature_ID,substr(root$InChIKey,1,14))
ix <- which(dem)
ix <- ix[order(root$QC_RSD[ix],-root$Annotation_score[ix],root$Feature_ID[ix])]
ix <- ix[!duplicated(connection[ix])]
ix <- ix[root$SubClass[ix] %in% aromatic_classes]
stopifnot(setequal(root$Feature_ID[ix],root$Feature_ID[root$Aromatic_candidate]))
blocks <- split(seq_along(root_samples),factor(substr(root_samples,1,1),levels=c("L","M","H")))
rv_KO <- rv_test(root_x[,ix,drop=FALSE],target_ko[root_samples,],blocks)
rv_PAH <- rv_test(root_x[,ix,drop=FALSE],loss[root_samples,],blocks)

class_counts <- sort(table(root$SuperClass[dem]),decreasing=TRUE)
class_counts <- class_counts[class_counts>=2]
class_codes <- setNames(sprintf("D%02d",seq_along(class_counts)),names(class_counts))
dem_z <- scale(root_x[,dem,drop=FALSE])
dem_classes <- root$SuperClass[dem]
class_scores <- sapply(names(class_counts),function(k)
  rowMeans(dem_z[,which(dem_classes==k),drop=FALSE]))
colnames(class_scores) <- unname(class_codes)
perms6 <- as.matrix(expand.grid(rep(list(1:6),6)))
perms6 <- perms6[apply(perms6,1,function(v) length(unique(v))==6),]
class_associations <- bind_rows(lapply(levels(root_group),function(g) {
  use <- root_group==g
  mutate(spearman_permutation(class_scores[use,,drop=FALSE],
    set_tpm[root_samples[use],,drop=FALSE],perms6,exact=TRUE),Group=g)
}))

env <- cbind(guild,soil_traits[,c("pH","TOC","TN","EPS")])
predictors <- as.data.frame(scale(cbind(log2(guild+1),env[,5:8])))
target_dist <- vegdist(target_ko,"bray")
dbRDA <- dbrda(target_dist~Ba+Fu+OP+He+pH+TOC+TN+EPS,data=predictors)
set.seed(20261124)
dbRDA_overall <- anova(dbRDA,permutations=9999)
dbRDA_marginal <- anova(dbRDA,by="margin",permutations=9999)
dbRDA_R2 <- RsquareAdj(dbRDA)$r.squared
dbRDA_delta_R2 <- dbRDA_marginal[names(predictors),"SumOfSqs"]/dbRDA$tot.chi
set.seed(20261124)
perms36 <- t(replicate(99999,sample.int(36)))
environment_associations <- spearman_permutation(env,set_tpm,perms36)

#### 5. MAG functional breadth and PAH regressions (Figs. S10-S11, S14-S15)
mag_organization <- organization(mag_x,inv,sets)
organization_tests <- welch_groups(mag_organization,meta$Group)
cluster_A <- t(rowsum(t(mag_x),mag$ANI95_cluster))
cluster_I <- 1*(rowsum(inv,mag$ANI95_cluster)>0)
high_quality <- mag$Completeness_percent>=90 & mag$Contamination_percent<5
variants <- list("99% catalog"=mag_organization[,"Breadth"],
                  "95% clusters"=organization(cluster_A,cluster_I,sets)[,"Breadth"],
                  "Higher-completeness subset"=organization(mag_x[,high_quality],
                    inv[high_quality,,drop=FALSE],sets)[,"Breadth"])
set.seed(20261125)
breadth_sensitivity <- bind_rows(lapply(names(variants),function(k) {
  z <- variants[[k]]
  bs <- replicate(9999,{
    i <- sample.int(36,36,replace=TRUE)
    cor(z[i],rate[i],method="spearman")
  })
  ci <- quantile(bs,c(.025,.975),na.rm=TRUE)
  data.frame(Variant=k,R=cor(z,rate,method="spearman"),Lo=unname(ci[1]),Hi=unname(ci[2]))
}))
breadth_adjusted <- anova(lm(rate~meta$Group),
                          lm(rate~meta$Group+mag_organization[,"Breadth"]))
regression <- function(x,y) lm(y~x,data=data.frame(x=x,y=y))
association_models <- c(
  setNames(lapply(1:8,function(j) regression(log2(set_tpm[,j]),rate)),names(sets)),
  setNames(lapply(colnames(guild),function(g) regression(log2(guild[,g]+1),rate)),
           colnames(guild)),
  list(Acrobeloides_PAH=regression(log2(nem_genus[,"Acrobeloides"]+1),rate),
       Acrobeloides_MAG18=regression(log2(nem_genus[,"Acrobeloides"]+1),log2(mag18+1)),
       MAG18_PAH=regression(log2(mag18+1),rate),
       Acrobeloides_MAG39=regression(log2(nem_genus[,"Acrobeloides"]+1),log2(mag_x[,"MAG39"]+1)),
       Breadth_PAH=regression(mag_organization[,"Breadth"],rate),
       Effective_MAGs_PAH=regression(mag_organization[,"Effective_MAGs"],rate)))
association_results <- regression_summary(association_models)
