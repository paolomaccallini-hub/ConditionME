# file name: ConditionME_main
#
# Within-dataset conditional tissue analysis (FUMA step 2) on the MetaME tissue
# analyses of DecodeME (DME_1) and DecodeME + MVP (DME_1_MVP)
#
# The marginal analysis is FUMA's own (FUMA v1.8.3, GTEx v8, 54 tissues), as in
# the preprint "Biological Insights from GWAS and WGS of ME/CFS" (Table 3,
# Figure 3): its gene results (magma.genes.raw) and tissue results
# (magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out) are downloaded from the MetaME_POST
# repo. Here we only run MAGMA joint model on every pair of significant tissues and then
# the forward selection of FUMA's step 2.
#
# Needs: R (data.table, ggplot2, yaml) and MAGMA installation (see config.yml)
#
source("ConditionME_func.R",echo=F)
#
# Settings ---------------------------------------------------------------------
#
datasets<-c("DME_1","DME_1_MVP")
fuma_files<-c("magma.genes.raw","magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out")
repo_raw<-"https://raw.githubusercontent.com/paolomaccallini-hub/MetaME_POST/main/FUMA"
fuma_dirs<-setNames(file.path("Data","FUMA_MetaME",datasets),datasets)
gtex_file<-"Data/gtex_v8_ts_avg_log2TPM.txt"
out_dir<-"Output"
label<-"gtex_v8_54"
alpha<-0.05 # Bonferroni-corrected significance level for the marginal analysis
#
# Inputs -----------------------------------------------------------------------
#
# FUMA files of the preprint (FUMA v1.8.3, from https://github.com/paolomaccallini-hub/MetaME_POST/tree/main/FUMA) 
# and FUMA's GTEx v8 expression file, all stored in Data
#
inputs<-c(file.path(rep(fuma_dirs,each=length(fuma_files)),fuma_files),gtex_file)
missing<-inputs[!file.exists(inputs)]
if (length(missing)>0) stop("Input files not found: ",paste(missing,collapse=", "))
if (!dir.exists(out_dir)) dir.create(out_dir,recursive=TRUE)
#
# Loop over the FUMA analyses --------------------------------------------------
#
for (ds in datasets) {
  fuma_dir<-fuma_dirs[[ds]]
  genes_raw<-file.path(fuma_dir,"magma.genes.raw")
  marg_gsa<-file.path(fuma_dir,"magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out")
  prefix<-file.path(out_dir,paste0("MetaME_",ds,"_",label))
  #
  # Marginal results from FUMA, with Bonferroni and FDR corrections
  #
  marg<-fread(marg_gsa,skip="VARIABLE")
  marg[,VARIABLE:=FULL_NAME]
  marg[,P_bonf:=pmin(P*nrow(marg),1)]
  marg[,P_FDR:=p.adjust(P,method="BH")]
  setorder(marg,P)
  marg_file<-paste0(prefix,"_results.tsv")
  fwrite(marg,marg_file,sep="\t")
  sig<-marg[P_bonf<=alpha]
  print(paste(ds,":",nrow(sig),"Bonferroni-significant tissues"))
  #
  # Joint pairs and step 2 (only with at least two significant tissues)
  #
  summary_file<-NULL
  if (nrow(sig)>=2) {
    pairs<-MAGMA_joint_pairs(genes_raw=genes_raw,covar_file=gtex_file,
                             joint_pairs=sig$VARIABLE,
                             out=paste0(prefix,"_jointpairs"))
    FUMA_my_step2(pairs,sig,prefix)
    summary_file<-paste0(prefix,"_my_step1_2_summary.tsv")
  }
  #
  # Plot: marginal -log10 P, coloured by step 2 outcome
  #
  plot_tissues(marg_file,summary_file,paste0(prefix,"_tissues.png"),title=ds)
}
#
# Tissue correlation------------------------------------------------------------
#
Tissue_cor()
