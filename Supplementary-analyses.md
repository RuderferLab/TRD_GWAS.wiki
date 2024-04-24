# Scripts for Supplemental figures and tables

# Step 4: PRS association analyses
## 4.1 PRS of meta-analysis
LOO_${site} where summary statistic of site among VUMC, MGB, and MVP is excluded from meta-analysis. Geisinger is not excluded for \
ie) LOO_VUMC

## 4.2 Generating PRS of psychiatric traits within VUMC and MGB cohort
PRS weights are generated using PRSCS from the most recent publicly available PGC GWAS of Depression, Bipolar Disorder, and Schizophrenia. PMID of studies used are available in Supplementary Tables.

Sample script of generating PRS from PRSCS using PGC sumstat:
```{bash}
# Generating PRS weights
file=$1
name=$2
N=$3
out=$4

for((i = 1; i < 23; i++)){
python ~/software/PRScs/PRScs.py \
    --ref_dir /data/ruderferlab/software/PRScs/ldblk_1kg_eur \
    --bim_prefix=/data/ruderferlab/projects/biovu/data/geno/MEGAV3_0504_2022.EUR.WG \
    --sst_file=${file} \
    --n_gwas=${N} \
    --phi=1e-2 \
    --chrom ${i} \
    --out_dir=${out}
}

cat ${name}.prscs_weights_pst_eff_a1_b0.5_phi1e-02_chr* >> ${name}.prscs.scores

# Generating PRS per genotyped person
plink1.9 \
    --bfile /data/ruderferlab/projects/biovu/data/geno/MEGAV3_0504_2022.EUR.WG \
    --score ${name}.prscs.scores 2 4 6 \
    --out $out/${name}.mega_eur_v3.prscs &

```

## 4.3 Association of PRS with TRD prediction scores
Association of polygenic risk scores (PRS) generated using either TRD meta-analyses (TRD_VUMC or TRD_MGB) or psychiatric traits (Depression, Bipolar Disorder, Schizophrenia) with TRD prediction scores (TRD phenotype) using either the VUMC or MGB model.

## VUMC LOO PRS association
```{R}
library(data.table); library(plyr); library(dplyr)
trd = fread("trd_predictions_final_all_MEGA_EUR_v3.pheno") # phenotype file with ECT outcome
ect = trd[outcome == 1]$IID

pc = fread("MEGAV3_NonMEGA_MAF005HWE_Covariates-04-22-2022.txt") # Covariates file
names(pc) = c("FID","IID","sex","age","age_sq", "pc1","pc2","pc3","pc4","pc5","pc6","pc7","pc8","pc9","pc10","pc11","pc12","pc13","pc14","pc15","pc16","pc17","pc18","pc19","pc20")
all= fread("mdd_all_bmi_ect.psv")

vtrd = fread("202205_updated_MVP_MGB_VU_LOO_VUMC_normvu.0.8n/LOO_VUMC_normvu.mega_eur_v3.prscs.profile") # VU model LOO PRS
vtrd = vtrd[,c(1,6)]; colnames(vtrd)=c("IID","vtrd")
mtrd = fread("202205_updated_MVP_MGB_VU_LOO_VUMC_normmgh.0.8n/LOO_VUMC_normmgh.mega_eur_v3.prscs.profile") # MGB model LOO PRS
mtrd = mtrd[,c(1,6)]; colnames(mtrd)=c("IID","mtrd")
# psych PRS
bp = read.table("PGC3_BIP.mega_eur_v3.prscs.profile",header=T) #PGC3 BIP
bp = bp[,c(2,6)]; names(bp)[2]="bp"

sz = read.table("PGC3_SCZ.mega_eur_v3.prscs.profile",header=T) #PGC3 SCZ
sz = sz[,c(2,6)]; colnames(sz)=c("IID","sz")

md_sxs = read.table("MDD_sxs.mega_eur_v3.prscs.profile",header=T) #Depression GWAS 2019
md_sxs = md_sxs[,c(2,6)]; names(md_sxs)[2]="mdd_sxs"

prs = merge(mtrd, vtrd, by = "IID")
prs = merge(prs, bp, by = "IID")
prs = merge(prs, sz, by = "IID")
prs = merge(prs, md_sxs, by = "IID")

prs = merge(prs,pc[,-1],by="IID")
prs2 = merge(prs,trd[,-1], by = "IID")
prs3 = merge(prs2, all[,c(1,29)], by.x = "IID", by.y = "GRID")

# normalization with non-ECT control to scale beta
df5=prs3
stdev = sd(df5[which(outcome==0),]$sz)
mu = mean(df5[which(outcome==0),]$sz)
df5$sz = (df5$sz-mu)/stdev

a=summary(glm(norm_vu ~ sz + sex + age + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5)); a$coefficients["sz",]; a$df.null+1
a=summary(glm(norm_mgh ~ sz + sex + age + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5)); a$coefficients["sz",]; a$df.null+1


```

## MGB LOO PRS association
```{R}
# association of TRD GWAS, MDD, BIP, SCZ into TRD prediction scores and med-TRD
setwd("/data/ruderferlab/projects/biovu/trd/results/prs/LOO_MGB")
library(data.table); library(dplyr)
df= fread("trd_model_predictions_biobankonly_20220128.csv") # file with TRD prediction scores, gender and age
names(df) = c("GRID", "geno", "OUTCOME", "mgh", "vu")
# normalize scores
df$norm_vu <- qnorm((rank(df$vu,na.last="keep")-0.5)/sum(!is.na(df$vu)))
df$norm_mgh <- qnorm((rank(df$mgh,na.last="keep")-0.5)/sum(!is.na(df$mgh)))

pc = fread("rpid_eur_pbk_unrel.pca.eigenvec") # covariates file
names(pc) = c("FID","GRID","pc1","pc2","pc3","pc4","pc5","pc6","pc7","pc8","pc9","pc10","pc11","pc12","pc13","pc14","pc15","pc16","pc17","pc18","pc19","pc20")
demo=fread("BiobankPortal_rhp0_2021-06-15-153737.phe"); names(demo)[1] = "GRID"; demo$GRID <- as.integer(demo$GRID)
pc = merge(pc, demo, by = "GRID", all.x=T)

vtrd = fread("trd_LOO_normvu_PRS.sscore") # VU model LOO PRS
vtrd = vtrd[,c(1,10)]; colnames(vtrd)=c("GRID","vtrd")
mtrd = fread("trd_LOO_normmgh_v2_PRS.sscore") # MGB model LOO PRS
mtrd = mtrd[,c(1,10)]; colnames(mtrd)=c("GRID","mtrd")
bp = read.table("BIP_into_MGH.sscore",header=F) # PGC3 BIP
bp = bp[,c(2,6)]; colnames(bp)=c("GRID", "bp")
scz = read.table("SCZ_into_MGH.sscore",header=F) #PGC3 SCZ
scz = scz[,c(2,6)]; colnames(scz)=c("GRID", "scz")
md_sxs = read.table("MDD_into_MGH.sscore",header=F) # Depression GWAS 2019
md_sxs = md_sxs[,c(2,6)]; colnames(md_sxs)=c("GRID", "md_sxs")

prs = merge(df, vtrd, by = "GRID")
prs = merge(prs, mtrd, by = "GRID")
prs = merge(prs, bp, by = "GRID")
prs = merge(prs, scz, by = "GRID")
prs = merge(prs, md_sxs, by = "GRID")
df2=merge(prs,pc, by = "GRID")

# PRS association of VU model GWAS as Discovery GWAS and normalized TRD model prediction scores as target trait
# normalization of PRS based on ECT cases
df5=df2
stdev = sd(df5[which(df5$OUTCOME==0),]$vtrd)
mu = mean(df5[which(df5$OUTCOME==0),]$vtrd)
df5$vtrd = (df5$vtrd-mu)/stdev

a=summary(glm(norm_vu ~ vtrd + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["vtrd",]; a$df.null+1 # last item is N
a=summary(glm(norm_mgh ~ vtrd + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["vtrd",]; a$df.null+1

# PRS association of MGB model GWAS as Discovery GWAS and normalized TRD model prediction scores as target trait
df5=df2
stdev = sd(df5[which(df5$OUTCOME==0),]$mtrd)
mu = mean(df5[which(df5$OUTCOME==0),]$mtrd)
df5$mtrd = (df5$mtrd-mu)/stdev

a=summary(glm(norm_vu ~ mtrd + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["mtrd",]; a$df.null+1
a=summary(glm(norm_mgh ~ mtrd + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["mtrd",]; a$df.null+1

# PRS association of PGC Depressive Symptoms GWAS as Discovery GWAS and normalized TRD model prediction scores as target trait
df5=df2
stdev = sd(df5[which(df5$OUTCOME==0),]$md_sxs)
mu = mean(df5[which(df5$OUTCOME==0),]$md_sxs)
df5$md_sxs = (df5$md_sxs-mu)/stdev

a=summary(glm(norm_vu ~ md_sxs + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["md_sxs",]; a$df.null+1
a=summary(glm(norm_mgh ~ md_sxs + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["md_sxs",]; a$df.null+1

# PRS association of PGC3 Bipolar Disorder GWAS as Discovery GWAS and normalized TRD model prediction scores as target trait
df5=df2
stdev = sd(df5[which(df5$OUTCOME==0),]$bp)
mu = mean(df5[which(df5$OUTCOME==0),]$bp)
df5$bp = (df5$bp-mu)/stdev

a=summary(glm(norm_vu ~ bp + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["bp",]; a$df.null+1
a=summary(glm(norm_mgh ~ bp + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["bp",]; a$df.null+1

# PRS association of PGC3 Schizophrenia GWAS as Discovery GWAS and normalized TRD model prediction scores as target trait
df5=df2
stdev = sd(df5[which(df5$OUTCOME==0),]$scz)
mu = mean(df5[which(df5$OUTCOME==0),]$scz)
df5$scz = (df5$scz-mu)/stdev

a=summary(glm(norm_vu ~ scz + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["scz",]; a$df.null+1
a=summary(glm(norm_mgh ~ scz + pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, data = df5));a$coefficients["scz",]; a$df.null+1
```
