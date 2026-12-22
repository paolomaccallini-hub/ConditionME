# file name: ConditionME_func
#
# Functions for the within-dataset conditional tissue analysis (FUMA step 2)
# of the MetaME tissue analyses. Extracted from EnDGAME.
#
library(data.table)
library(ggplot2)
library(yaml)
#
# Read configuration -----------------------------------------------------------
#
config<-read_yaml("config.yml")
magma_exe<-config$magma$exe        # path to the MAGMA executable
use_wsl<-isTRUE(config$magma$wsl)  # TRUE: Linux MAGMA called through WSL (Windows)
#
# Paths for MAGMA ---------------------------------------------------------------
#
# With WSL, Windows paths are converted to /mnt/<drive>/...; otherwise they are
# only made absolute
#
magma_path<-function(p) {
  p<-normalizePath(p,winslash="/",mustWork=FALSE)
  if (use_wsl) p<-sub("^([A-Za-z]):",paste0("/mnt/\\L\\1"),p,perl=TRUE)
  p
}
#
# MAGMA joint-pairs gene-property analysis -------------------------------------
#
# Runs MAGMA --gene-covar on a genes.raw file with every pair of the variables
# in joint_pairs (each tissue conditional on the other), one-sided
# (direction-covar=greater) and conditioning on the column "Average", as FUMA
# does for its tissue analyses.
#
# genes_raw: MAGMA genes.raw file (here FUMA's magma.genes.raw)
# covar_file: gene covariate file (gtex_v8_ts_avg_log2TPM.txt)
# joint_pairs: variable names (the significant tissues)
# out: output prefix (MAGMA writes <out>.gsa.out and <out>.log)
#
# Writes <out>_results.tsv and returns the table: two rows per MODEL, P of
# each variable conditional on the other (NA where MAGMA could not fit the
# pair, i.e. colinear variables)
#
MAGMA_joint_pairs<-function(genes_raw,covar_file,joint_pairs,out,
                            direction="greater",condition_hide="Average") {
  if (!file.exists(genes_raw)) stop("genes.raw not found: ",genes_raw)
  if (!file.exists(covar_file)) stop("Covariate file not found: ",covar_file)
  joint_pairs<-unique(joint_pairs)
  if (length(joint_pairs)<2) stop("joint_pairs needs at least two variables")
  if (any(grepl("[ ,]",joint_pairs))) stop("Variable names in joint_pairs cannot contain spaces or commas")
  if (any(joint_pairs%in%condition_hide)) stop("Variables in condition_hide cannot be in joint_pairs")
  if (!dir.exists(dirname(out))) dir.create(dirname(out),recursive=TRUE)
  #
  model<-c(paste0("direction-covar=",direction),
           paste0("condition-hide=",paste(condition_hide,collapse=",")),
           paste0("analyse=list,",paste(joint_pairs,collapse=",")),
           "joint-pairs")
  args<-c("--gene-results",shQuote(magma_path(genes_raw)),
          "--gene-covar",shQuote(magma_path(covar_file)),
          "--model",model,
          "--out",shQuote(magma_path(out)))
  if (use_wsl) {
    cmd<-"wsl"; args<-c(magma_exe,args)
  } else {
    cmd<-magma_exe
  }
  print(paste(cmd,paste(args,collapse=" ")))
  status<-system2(cmd,args,stdout=TRUE,stderr=TRUE)
  #
  log_file<-paste0(out,".log")
  if (!file.exists(log_file)) stop("MAGMA did not write a log file!")
  writeLines(readLines(log_file))
  gsa_out<-paste0(out,".gsa.out")
  if (!is.null(attr(status,"status")) || !file.exists(gsa_out)) {
    stop("Something went wrong with MAGMA! See ",log_file)
  }
  #
  res<-fread(gsa_out,skip="VARIABLE")              # skip the "#" header lines
  if ("FULL_NAME"%in%colnames(res)) res[,VARIABLE:=FULL_NAME] # full names, not truncated ones
  n_exp<-choose(length(joint_pairs),2)
  n_obs<-length(unique(res$MODEL))
  print(paste("Pairs expected:",n_exp,"- pairs in output:",n_obs))
  if (n_obs<n_exp) warning("Fewer pairs than expected: check variable names and the log")
  fwrite(res,paste0(out,"_results.tsv"),sep="\t")
  res
}
#
# Within-dataset conditional analysis (my FUMA step 2) -------------------------
#
# Forward selection among significant tissues or cell-type marginal regressions, 
# following the procedure of Watanabe et al. 2019 as implemented in 
# https://github.com/vufuma/FUMA-webapp/blob/master/scripts/magma_celltype/magma_celltype.R
#
# INPUT
#
# pairs: table from MAGMA_gene_level(..., joint_pairs=...), or its
# _results.tsv: two rows per MODEL, P conditional on the other variable, P
# missing (NA) for pairs MAGMA could not fit (colinear)
#
# marginal: rows of the marginal results table (MAGMA_gene_level without
# joints, or its _results.tsv) for the significant variables only
#
# out_prefix: path prefix for the output files (e.g. the prefix of the marginal
# results, MAGMA/Tissues/<genes>_gtex_v8_54). 
#
# OUTPUT
#
#   <out_prefix>_my_step2.tsv: one row per variable per pair (as FUMA's
#     magma_celltype_step2.txt): MODEL, VARIABLE, NGENES, BETA, BETA_STD, SE,
#     P (conditional), Marginal.P, PS
#   <out_prefix>_my_step1_2_summary.tsv: one row per significant variable (as
#     FUMA's step1_2_summary.txt): marginal results, cond_state, cond_with
#     (the variables it was compared with) and step3 (1 = independent
#     signal, 0 = dropped)
#
FUMA_my_step2<-function(pairs,marginal,out_prefix) {
  #
  # Check: we need at least two significant variables
  #
  if (nrow(marginal)<2) stop("Step 2 needs at least two significant variables")
  #
  # Edit VARIABLE using FULL_NAME
  #
  if ("FULL_NAME"%in%colnames(pairs)) pairs$VARIABLE<-pairs$FULL_NAME
  if ("FULL_NAME"%in%colnames(marginal)) marginal$VARIABLE<-marginal$FULL_NAME
  #
  # Prepare data frame to use for forward selection, the equivalent of FUMA's
  # step1_2_summary.txt
  #
  mysummary<-marginal
  mysummary$cond_state<-NA  # it stores tissue B state
  mysummary$cond_with<-NA   # it stores tissue B name
  mysummary$step3<-NA       # it is one idf tissue A is retained, 0 otherwise 
  #
  # Edit: drop columns we do not need
  #
  marginal<-subset.data.frame(marginal,select=c("VARIABLE","P"))
  pairs$FULL_NAME<-NULL
  colnames(marginal)<-c("VARIABLE","Marginal.P")
  marginal<-marginal[order(Marginal.P,decreasing=F),] # from most significant marginal P value 
  #
  # Check: pairs must be included in marginal's rows
  #
  missing_vars<-setdiff(marginal$VARIABLE,pairs$VARIABLE)
  if (length(missing_vars)>0) stop("Not in the pairs table: ",paste(missing_vars,collapse=", "))
  #
  # Add marginal P values to pairs
  #
  mymodels<-merge(pairs,marginal,by="VARIABLE")
  #
  # Calculate Proportional Significance
  #
  mymodels$PS<-log10(mymodels$P)/log10(mymodels$Marginal.P)
  #
  # Order: within each pair, lower marginal P first
  #
  setorder(mymodels,MODEL,Marginal.P)
  #
  # Add a column that indicates variables that have been dropped
  #
  marginal$checked<-rep(0,nrow(marginal)) 
  #
  # Add a column that idicates pairs that have been evaluated
  #
  mymodels$checked<-rep(0,nrow(mymodels))
  #
  # This helper will perform the check over variables and models,
  # dropping variables and models we won't study.
  # drop: logical variable, it is TRUE when Tissue B must be dropped, it is FALSE
  # when it is retained
  #
  check_me<-function(drp,mymodels,marginal) {
    #
    if (drp) {
      #
      # mark Tissue B as checked in marginal
      #
      marginal[VARIABLE==mymodel$VARIABLE[2]]$checked<-1
      #
      # mark the pairs including Tissue B as checked in mymodels
      #
      temp<-subset.data.frame(mymodels,VARIABLE==mymodel$VARIABLE[2])
      mout<-temp$MODEL
      mymodels[MODEL%in%mout]$checked<-1
      #  
    } 
    return(list(mymodels,marginal))
  }
  #
  # Forward selection: when one variable is dropped, it is not considered again
  #
  for (var in marginal$VARIABLE) { # select the variable
    #
    # Did we already drop this variable?
    #
    if (marginal[VARIABLE==var]$checked==1) next
    #
    # Select all models involving var
    #
    df<-subset.data.frame(mymodels,VARIABLE==var)
    mods<-unique(df$MODEL)
    df<-subset.data.frame(mymodels,MODEL%in%mods)
    #
    # Check the FLIP condition 
    #
    myflip<-data.frame(flip=rep(0,length(mods)),Marginal.P=rep(NA,length(mods)),
                       VARIABLE=rep(NA,length(mods)))
    h<-1
    for (m in mods) {
      mymodel<-subset.data.frame(df,MODEL==m)
      if (any(mymodel$checked==1)) next
      if (!is.na(mymodel$P[1])) {
        if (mymodel$PS[1]<0.2&mymodel$PS[2]>=0.2) {
          myflip$flip[h]<-1
          myflip$Marginal.P[h]<-mymodel$Marginal.P[2]
          myflip$VARIABLE[h]<-mymodel$VARIABLE[2]
        }
        h<-h+1  
      }
    }
    myflip<-subset.data.frame(myflip,!is.na(Marginal.P))
    #
    # If flip occurred, select all models involving tissue B. If more than one
    # variable meets the condition for flip, select variable with lowest marginal P value.
    # Note that the new Tissue A (old Tissue B) is never checked for flip itself.
    # This seems a possible weakness of the original FUMA script.
    #
    if (nrow(myflip)>0) {
      #
      myflip<-myflip[order(myflip$Marginal.P,decreasing=F),]
      var<-myflip$VARIABLE[1]
      #
      df<-subset.data.frame(mymodels,VARIABLE==var)
      mods<-unique(df$MODEL)
      df<-subset.data.frame(mymodels,MODEL%in%mods)
      #
    }
    #
    # Work on one model at the time (of the one involving var)
    #
    for (m in mods) { # select the model
      #
      # Select the model 
      #
      mymodel<-subset.data.frame(df,MODEL==m)
      if (mymodel$VARIABLE[1]!=var) mymodel<-mymodel[c(2,1),] # if flip occurred, switch positions
      #
      # Has this pair alread been evaluated?
      #
      if (all(mymodel$checked==0)) {
        #
        # Check colinearity (NAs in joint models)
        #
        if (all(is.na(mymodel$P))) {
          #
          # tissues A and B are colinear, therefore we retain tissue A
          #
          index<-which(mysummary$VARIABLE==mymodel$VARIABLE[1])
          mysummary$cond_with[index]<-paste0(c(mysummary$cond_with[index],mymodel$VARIABLE[2]),collapse=";")
          mysummary$cond_state[index]<-paste0(c(mysummary$cond_state[index],"colinear"),collapse=";")   
          #
          index<-which(mysummary$VARIABLE==mymodel$VARIABLE[2])
          mysummary$cond_with[index]<-mymodel$VARIABLE[1]
          mysummary$cond_state[index]<-"colinear-drop"   
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        } 
        #
        # Positions of tissue A and tissue B on mysummary
        #
        i.A<-which(mysummary$VARIABLE==mymodel$VARIABLE[1])
        i.B<-which(mysummary$VARIABLE==mymodel$VARIABLE[2])
        #
        # Check independence (condition 1)
        #
        if (all(mymodel$PS>=0.8)) {
          #
          # Independent: no labels (as in FUMA), the pair is simply removed
          #
          next
        }
        #
        # Condition 2
        #
        if (all(mymodel$P>=0.05)) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"joint-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 3
        #
        if (all(mymodel$PS<0.2)) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"partial-joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"joint-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 4
        #
        if (mymodel$PS[1]>=0.5&mymodel$P[2]>=0.05) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"main"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 5
        #
        if (mymodel$PS[1]>=0.8&mymodel$PS[2]<0.2) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"main"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"partial-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 6
        #
        if (mymodel$PS[1]>=0.5&mymodel$PS[2]>=0.5) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"partial-joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"partial-joint"
          #
          next
        }
        #
        # Condition 7
        #
        if (all(mymodel$PS>=0.2)) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"partial-joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"partial-joint-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 8
        #
        if (mymodel$PS[1]>=0.2 & mymodel$P[2]>=0.05) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"partial-joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"joint-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
          next
        }
        #
        # Condition 9
        #
        if (mymodel$PS[1]>=0.2 & mymodel$PS[2]<0.2) {
          #
          mysummary$cond_state[i.A]<-paste0(c(mysummary$cond_state[i.A],"partial-joint"),collapse=";")
          mysummary$cond_with[i.A]<-paste0(c(mysummary$cond_with[i.A],mymodel$VARIABLE[2]),collapse=";")
          #
          mysummary$cond_with[i.B]<-mymodel$VARIABLE[1]
          mysummary$cond_state[i.B]<-"partial-joint-drop"
          #
          # Remove Tissue B and all the models with it 
          #
          mylist<-check_me(drp=TRUE,mymodels,marginal)
          mymodels<-mylist[[1]]
          marginal<-mylist[[2]]
          #
        }
      }
    }
    #
    # Mark all models involving var as checked
    #
    mymodels[MODEL%in%mods]$checked<-1
  }
  #
  # Edit
  #
  for (i in 1:nrow(mysummary)) {
    mysummary$cond_state[i]<-gsub("NA;","",mysummary$cond_state[i])
    mysummary$cond_state[i]<-gsub(";NA", "",mysummary$cond_state[i])
    mysummary$cond_with[i]<-gsub("NA;","",mysummary$cond_with[i])
    mysummary$cond_with[i]<-gsub(";NA","",mysummary$cond_with[i])
  } 
  #
  # Variables never labelled are independent; step3 = 0 for dropped variables (as in FUMA)
  #
  mysummary$cond_state[is.na(mysummary$cond_state)]<-"indep"
  mysummary$step3<-ifelse(grepl("drop",mysummary$cond_state),0,1)
  #
  # Save <out_prefix>_step2.tsv, the equivalent of FUMA's magma_celltype_step2.txt
  #
  fwrite(mymodels,paste0(out_prefix,"_my_step2.tsv"),sep="\t")
  #
  # Save <out_prefix>"_step1_2_summary.tsv", the equivalent of FUMA's step1_2_summary.txt
  #
  fwrite(mysummary,paste0(out_prefix,"_my_step1_2_summary.tsv"),sep="\t")
}  
#
# Plot tissue enrichment with FUMA step2 ---------------------------------------
#
# Bars give -log10 P of the marginal MAGMA gene-property analysis for every
# variable, sorted by P, with the Bonferroni threshold as a dashed line. Bars
# are coloured by outcome: independent signal in the conditional analysis
# (FUMA step 2, dark red), significant but dropped in step 2 (light red), not
# significant (grey). Without step 2 results, significant bars are dark red.
#
# results_file: marginal results table (needs VARIABLE or FULL_NAME, P, P_bonf)
# summary_file: the _my_step1_2_summary.tsv written by FUMA_my_step2() (needs
# VARIABLE, step3). Default NULL; also ignored if the file does not exist,
# so the plot can be drawn when step 2 was skipped (fewer than two
# significant variables)
# out_file: path of the image (e.g. "<prefix>_tissues.png"); the format
# follows the extension
# title: plot title (e.g. the meta-analysis or cohort name). Default NULL
#
# Writes out_file (7.2 x 4 in, 400 dpi) and returns its path, invisibly.
#
plot_tissues<-function(results_file,summary_file=NULL,out_file,title=NULL) {
  #
  res<-fread(results_file)
  if ("FULL_NAME"%in%colnames(res)) res[,VARIABLE:=FULL_NAME]
  res[,status:=ifelse(P_bonf<=0.05,"Significant","Not significant")]
  if (!is.null(summary_file) && file.exists(summary_file)) {
    s2<-fread(summary_file)
    res[status=="Significant" & VARIABLE%in%s2[step3==0,VARIABLE],status:="Significant, dropped in step 2"]
    res[status=="Significant" & VARIABLE%in%s2[step3==1,VARIABLE],status:="Independent signal (step 2)"]
  }
  res[,label:=gsub("_"," ",VARIABLE)]
  res[,label:=factor(label,levels=label[order(P)])]
  res[,mlogp:=-log10(P)]
  thr<- -log10(0.05/nrow(res))
  cols<-c("Independent signal (step 2)"="#B2182B","Significant, dropped in step 2"="#F4A582",
          "Significant"="#B2182B","Not significant"="grey75")
  p<-ggplot(res,aes(x=label,y=mlogp,fill=status))+
    geom_col(width=0.8)+
    geom_hline(yintercept=thr,linetype="dashed",linewidth=0.4)+
    scale_fill_manual(values=cols,breaks=intersect(names(cols),unique(res$status)),name=NULL)+
    scale_y_continuous(expand=expansion(mult=c(0,0.05)))+
    labs(x=NULL,y=expression(-log[10](P)),title=title,
         caption=paste0("Dashed line: Bonferroni threshold (",nrow(res)," tissues)."))+
    theme_classic(base_size=9)+
    theme(axis.text.x=element_text(angle=60,hjust=1,size=6.5),legend.position=c(0.75,0.85),
          plot.caption=element_text(size=7,hjust=0),plot.margin=margin(5,5,5,40))
  ggsave(out_file,p,width=7.2,height=4,dpi=400)
  invisible(out_file)
  #
}
#
# Tissue_correlation -----------------------------------------------------------
#
# Correlation between GTEx v8 tissues, computed across genes on the MAGMA
# covariate file (one row per gene, one column per tissue, average log2 TPM).
# Two heatmaps: all 54 tissues, and brain regions plus pituitary only.
# Tissues are ordered by hierarchical clustering (average linkage, 1 - r as
# distance).
#
Tissue_cor<-function() {
  #
  # Settings 
  #
  expr_file<-file.path("Data","gtex_v8_ts_avg_log2TPM.txt")
  out_dir<-"Output"
  if (!dir.exists(out_dir)) dir.create(out_dir,recursive=TRUE)
  #
  # Heatmap of the correlations between a set of tissues 
  #
  # expr: expression table (first column: gene ID)
  # tissues: columns of expr to use
  # out_file: image path; the format follows the extension
  #
  # Returns the correlation matrix, in clustering order, invisibly
  #
  plot_tissue_correlation<-function(expr,tissues,out_file,width=9,height=8,text_size=6) {
    R<-cor(expr[,..tissues],use="pairwise.complete.obs")
    ord<-hclust(as.dist(1-R),method="average")$order
    R<-R[ord,ord]
    #
    # Long format for ggplot
    #
    labs<-gsub("_"," ",rownames(R))
    df<-data.frame(T1=factor(rep(labs,times=ncol(R)),levels=labs),
                   T2=factor(rep(labs,each=nrow(R)),levels=labs),
                   r=as.vector(R))
    #
    p<-ggplot(df,aes(x=T1,y=T2,fill=r))+
      geom_tile()+
      scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",
                           midpoint=median(R[upper.tri(R)]),name="Pearson r")+
      coord_fixed()+
      theme_minimal(base_size=8)+
      theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=text_size),
            axis.text.y=element_text(size=text_size),
            axis.title=element_blank(),
            panel.grid=element_blank())
    ggsave(out_file,p,width=width,height=height,units="in",dpi=300,bg="white")
    invisible(R)
  }
  #
  # Expression matrix 
  #
  expr<-fread(expr_file)
  tissues<-setdiff(colnames(expr),c(colnames(expr)[1],"Average"))
  #
  # All tissues
  #
  R_all<-plot_tissue_correlation(expr,tissues,file.path(out_dir,"GTEx_v8_tissue_correlation.png"))
  #
  # Brain regions and pituitary
  #
  brain<-c(grep("^Brain_",tissues,value=TRUE),"Pituitary")
  R_brain<-plot_tissue_correlation(expr,brain,file.path(out_dir,"GTEx_v8_brain_pituitary_correlation.png"),
                                   width=6,height=5,text_size=8)
  #
  print(round(R_brain,3))
}