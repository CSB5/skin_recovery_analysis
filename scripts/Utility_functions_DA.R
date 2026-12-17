library(emmeans)
library(nlme)
significance <- function(x) if_else(x<0.05, "s", "ns")
filterprofilesspeciesmd <- function(taxa, num, metadata_all)
{
  taxa[taxa < 0.1] <- 0
  taxa_sd <- taxa %>%
    rownames_to_column('taxa') %>% 
    melt(variable.name = 'library_id') %>% 
    left_join(metadata_all, by='library_id') %>% 
    dplyr::select(c('taxa',  'value', 'conc_ng_u_l'))%>% group_by(taxa) %>% 
    summarize(sd=sd(as.numeric(value)),
              mean=mean(as.numeric(value)),
              cor=cor(as.numeric(value),as.numeric(conc_ng_u_l)),
              count_nonzero=sum(value > 0))
  #browser()
  taxa_to_remove <- taxa_sd %>% filter(count_nonzero < num)
  taxa.fil <- taxa[!rownames(taxa) %in% taxa_to_remove$taxa,]
  return(list(taxa.fil, taxa_sd))
}
Gaussian_NB_methods<-function(df,metadf,correlation_AR=FALSE, countData=FALSE, method, nOTU=300){
  p_time_m1<-c()
  p_group_m1<-c()
  p_group_time_m1<-c()
  df_new<-cbind(metadf,df)
  
  options(warn=-1)#Suppress warnings 
  #browser()
  OTUnames = colnames(df)
  for(i in 1:nOTU){
    
    f<-if(countData) formula(paste(colnames(df[i]), "New_Time+Group+New_Time:Group+ offset(log(library.Size))", sep = "~")) else
      formula(paste(colnames(df[i]), "New_Time+Group+New_Time*Group", sep = "~"))
    args <- list(fixed = f, random = ~ 1 | Subject_ID_new, data = df_new)
    
    if (correlation_AR)
      args$correlation <- nlme::corSpatial() #AR1() #Spatial() #AR1()
    print(colnames(df[i]))
    if(method=="nbmm"){
      tryCatch( 
        { fit <-  do.call('glmm.nb', args = args)
      fit.summary <- summary(fit)
      p_time_m1[i]=fit.summary$tTable[2,5]
      p_group_m1[i]=fit.summary$tTable[3,5]
      p_group_time_m1[i]=fit.summary$tTable[4,5]},
      error = function(e) {
        p_time_m1[i]=NA
        p_group_m1[i]=NA
        p_group_time_m1[i]=NA})
    }
    else{
      if(sum(df[i]==0)>0){
        if(method=="zigmm"){
          tryCatch({
          fit <- do.call('lme.zig', args = args)
          fit.summary <- summary(fit)
          p_time_m1[i]=fit.summary$tTable[2,5]
          p_group_m1[i]=fit.summary$tTable[3,5]
          p_group_time_m1[i]=fit.summary$tTable[4,5]
        },
          error = function(e) {
            p_time_m1[i]=NA
            p_group_m1[i]=NA
            p_group_time_m1[i]=NA})
        }
          
        else if(method=="zinbmm"){
          tryCatch( { fit <-  do.call('glmm.zinb', args = args)
          fit.summary <- summary(fit)
          p_time_m1[i]=fit.summary$tTable[2,5]
          p_group_m1[i]=fit.summary$tTable[3,5]
          p_group_time_m1[i]=fit.summary$tTable[4,5]}, error = function(e) {
            p_time_m1[i]=NA
            p_group_m1[i]=NA
            p_group_time_m1[i]=NA})
        }
      }
      else{
        fit <-  do.call('lme', args = args)
        fit.summary <- summary(fit)
        p_time_m1[i]=fit.summary$tTable[2,5]
        p_group_m1[i]=fit.summary$tTable[3,5]
        p_group_time_m1[i]=fit.summary$tTable[4,5]
       # p_time_m1[i]=NA
      #  p_group_m1[i]=NA
       # p_group_time_m1[i]=NA
      }
    }
  } 
  #browser()
  p_value_DF<-data.frame(p_time=p_time_m1,
                         p_group=p_group_m1,
                         p_group_time=p_group_time_m1)
  p_value_DF<-cbind(OTU= colnames(df),p_value_DF,
                    mutate_each(p_value_DF,funs(significance)))
  return(p_value_DF)
}


Gaussian_NB_methods_onlytime<-function(df,metadf,correlation_AR=FALSE, countData=FALSE, method, nOTU=300){
  beta_coeff<-c()
  p_time_m1<-c()
  p_group_m1<-c()
  p_group_time_m1<-c()
  df_new<-cbind(metadf,df)
  all_fit <- c()
  options(warn=-1)#Suppress warnings 
  #browser()
  OTUnames = colnames(df)
  for(i in 1:nOTU){
    # if(colnames(df[i]) == 'Staphylococcus_hominis'){
    #   browser()
    # }
    f<-if(countData) formula(paste(colnames(df[i]), "New_Time+ offset(log(library.Size))", sep = "~")) else
      formula(paste(colnames(df[i]), "New_Time", sep = "~"))
    args <- list(fixed = f, random = ~New_Time | Subject_ID_new, data = df_new,
                 control = lmeControl(opt = "optim", maxIter = 1000, msMaxIter = 1000)) 
    
    if (correlation_AR)
      args$correlation <- nlme::corSpatial() #AR1() #Spatial() #AR1()
    print(colnames(df[i]))
    browser()
    if(method=="nbmm"){
      tryCatch( 
        { fit <-  do.call('glmm.nb', args = args)
        fit.summary <- summary(fit)
        p_time_m1[i]=fit.summary$tTable[2,5]
        beta_coeff[i]=fit.summary$tTable[2,1]},
        #p_group_m1[i]=fit.summary$tTable[3,5]
        #p_group_time_m1[i]=fit.summary$tTable[4,5]},
        error = function(e) {
          p_time_m1[i]=NA
          p_group_m1[i]=NA
          p_group_time_m1[i]=NA})
    }
    else{
      if(sum(df[i]==0)>0){
        if(method=="zigmm"){
          tryCatch({
            
            fit <- do.call('lme.zig', args = args)
            fit.summary <- summary(fit)
            p_time_m1[i]=fit.summary$tTable[2,5]
            beta_coeff[i]=fit.summary$tTable[2,1]
            fit.summary <- summary(emmeans(fit, pairwise~timepoints))
            tmp <- data.frame(fit.summary$contrasts)
            tmp$organism=colnames(df[i])
            tmp$Method <- 'ZIGMM'
            all_fit <- all_fit %>% rbind(tmp)
            #p_group_m1[i]=fit.summary$tTable[3,5]
            #p_group_time_m1[i]=fit.summary$tTable[4,5]
          },
          error = function(e) {
            p_time_m1[i]=NA
            p_group_m1[i]=NA
            p_group_time_m1[i]=NA})
        }
        
        else if(method=="zinbmm"){
          tryCatch( { fit <-  do.call('glmm.zinb', args = args)
          fit.summary <- summary(fit)
          p_time_m1[i]=fit.summary$tTable[2,5]
          beta_coeff[i]=fit.summary$tTable[2,1]},
          #p_group_m1[i]=fit.summary$tTable[3,5]
          #p_group_time_m1[i]=fit.summary$tTable[4,5]}, 
          error = function(e) {
            p_time_m1[i]=NA
            p_group_m1[i]=NA
            p_group_time_m1[i]=NA})
        }
        else if(method=='lme'){
          #print(args)
          fit <-  do.call('lme', args = args)
          fit.summary <- summary(fit)
          #print(fit.summary)
          p_time_m1[i]=fit.summary$tTable[2,5]
          beta_coeff[i]=fit.summary$tTable[2,1]
        }
      }
      else{
        fit <-  do.call('lme', args = args)
        fit.summary <- summary(fit)
        p_time_m1[i]=fit.summary$tTable[2,5]
        beta_coeff[i]=fit.summary$tTable[2,1]
        #p_group_m1[i]=fit.summary$tTable[3,5]
        #p_group_time_m1[i]=fit.summary$tTable[4,5]
        # p_time_m1[i]=NA
        #  p_group_m1[i]=NA
        # p_group_time_m1[i]=NA
      }
    }
  } 
  #browser()
  p_value_DF<-data.frame(OTU= colnames(df), p_time=p_time_m1, beta_val=beta_coeff)#,
                         #p_group=p_group_m1,
                         #p_group_time=p_group_time_m1)
  # p_value_DF<-cbind(OTU= colnames(df),p_value_DF,
  #                   mutate_each(p_value_DF,funs(significance)))
  return(p_value_DF)
}

zibrRes<-function(df,metadf, nOTU=300){
  #browser()
  p_time_m1<-c()
  p_group_m1<-c()
  p_group_time_m1<-c()
  
  
  df_cov = data.frame(Time = metadf$New_Time, Group=metadf$Group, 
                      Time_Group=metadf$New_Time*metadf$Group)
  options(warn=-1)#Suppress warnings 
  zibr.res = list()
  for(i in 1:nOTU){
    print(i)
    zibr.fit <- zibr(logistic_cov = df_cov, 
                     beta_cov = df_cov, 
                     Y =   df[,i]/100 , 
                     subject_ind = metadf$Subject_ID_new,
                     time_ind =  metadf$New_Time)
    zibr.res[[i]] <- zibr.fit
  }
  # zibr.res <-lapply(1:nOTU, function(i){
  #   zibr.fit <- zibr(logistic_cov = df_cov, 
  #                    beta_cov = df_cov, 
  #                    Y =   df[,i]/100 , 
  #                    subject_ind = metadf$Subject_ID_new,
  #                    time_ind =  metadf$New_Time)
  #   zibr.fit
  # })
  #browser()
  for(i in 1:nOTU){
    #ZIBR----
    zibr.fit <- zibr.res[[i]]
    p_time_m1[i]=zibr.fit$beta_est_table[2,2]
    p_group_m1[i]=zibr.fit$beta_est_table[3,2]
    p_group_time_m1[i]=zibr.fit$beta_est_table[4,2]
  }
  
  p_value_DF<-data.frame(p_time=p_time_m1,
                         p_group=p_group_m1,
                         p_group_time=p_group_time_m1)
  
  p_value_DF<-cbind(OTU= colnames(df),p_value_DF,
                    mutate_each(p_value_DF,funs(significance)))
  
  return(p_value_DF)
}


zibrRes_onlyTime<-function(df,metadf, nOTU=300){
  browser()
  p_time_m1<-c()
  p_group_m1<-c()
  p_group_time_m1<-c()
  
  
  df_cov = data.frame(Time = metadf$New_Time)
  options(warn=-1)#Suppress warnings 
  zibr.res = list()
  for(i in 1:nOTU){
    print(i)
    zibr.fit <- zibr(logistic_cov = df_cov, 
                     beta_cov = df_cov, 
                     Y =   df[,i]/100 , 
                     subject_ind = metadf$Subject_ID_new,
                     time_ind =  metadf$New_Time)
    zibr.res[[i]] <- zibr.fit
  }
  # zibr.res <-lapply(1:nOTU, function(i){
  #   zibr.fit <- zibr(logistic_cov = df_cov, 
  #                    beta_cov = df_cov, 
  #                    Y =   df[,i]/100 , 
  #                    subject_ind = metadf$Subject_ID_new,
  #                    time_ind =  metadf$New_Time)
  #   zibr.fit
  # })
  #browser()
  for(i in 1:nOTU){
    #ZIBR----
    zibr.fit <- zibr.res[[i]]
    p_time_m1[i]=zibr.fit$beta_est_table[2,2]
    #p_group_m1[i]=zibr.fit$beta_est_table[3,2]
    #p_group_time_m1[i]=zibr.fit$beta_est_table[4,2]
  }
  
  p_value_DF<-data.frame(OTU= colnames(df),p_time=p_time_m1) 
  
  return(p_value_DF)
}


splineR<-function(df_ra,metadf,nOTU=300){
  
  p_time<-c()
  p_group<-c()
  df_new<-cbind(metadf,df_ra)
  
  options(warn=-1)#Suppress warnings 
  #browser()
  splinectomeR.Time <-lapply(1:nOTU, function(i){
    
    args <- list(data = df_new, x = 'New_Time', y = colnames(df_ra[i]),
                 cases = 'Subject_ID_new', perms = 999)
   # browser()
    fit <- do.call('trendyspliner', args = args)
    fit
  })
  splinectomeR.Group <-lapply(1:nOTU, function(i){
    
    args <- list(data = df_new, x = 'New_Time', y = colnames(df_ra[i]),
                 cases = 'Subject_ID_new', perms = 999, category = 'Group', groups = c('1','2'))
    
    fit <- do.call('permuspliner', args = args)
    fit
  })
  for(i in 1:nOTU){
    #ZIGMM----
    fit.Time <- splinectomeR.Time[[i]]
    p_time[i]=fit.Time$pval
    fit.Group <- splinectomeR.Group[[i]]
    p_group[i]=fit.Group$pval
  }
  
  p_value_DF<-data.frame(p_time=p_time,
                         p_group=p_group)
  
  p_value_DF<-cbind(OTU= colnames(df_ra),p_value_DF,
                    mutate_each(p_value_DF,funs(significance)))
  
  return(p_value_DF)
}

lme_onlytime <- function(df,metadf,correlation_AR=FALSE, countData=FALSE, method, nOTU=300){
    beta_coeff<-c()
    p_time_m1<-c()
    all_fit <- data.frame()
    df_new<-cbind(metadf,df)
    
    options(warn=-1)#Suppress warnings 
    
    OTUnames = colnames(df)
    for(i in 1:nOTU){
      print(colnames(df[i]))
      #browser()
      f<-if(countData) formula(paste(colnames(df[i]), "timepoints+ offset(log(library.Size))", sep = "~")) else
        formula(paste(colnames(df[i]), "timepoints", sep = "~"))
      args <- list(fixed = f, random = ~timepoints | Subject_ID_new, data = df_new,
                   control = lmeControl(opt = "optim", maxIter = 1000, msMaxIter = 1000)) 
      
      tryCatch({fit <- do.call('lme', args = args)
      fit.summary <- summary(emmeans(fit, pairwise~timepoints))
      #print(fit.summary)
      #browser()
      tmp <- data.frame(fit.summary$contrasts)
      tmp$organism=colnames(df[i])
      tmp$Method <- 'LME'
      all_fit <- all_fit %>% rbind(tmp)},
      error = function(e) {
        f <- formula(paste(colnames(df[i]), "timepoints", sep = "~"))
        args <- list(f, data = df_new)
        fit <- do.call('lm', args=args)
        fit.summary <- summary(emmeans(fit, pairwise~timepoints))
        #print("error fn")
        #print(fit.summary)
        #browser()
        tmp <- data.frame(fit.summary$contrasts)
        tmp$organism=colnames(df[i])
        tmp$Method <- 'LM'
        all_fit <- all_fit %>% rbind(tmp)
        })
    }
    return(all_fit)}


#Notes on model
#random = ~ timepoints | Subject_ID_new allows each subject to have a different intercept and slope for timepoints.
#This models subject-specific trends rather than assuming a fixed effect for all.

lme_timeside <- function(df,metadf,correlation_AR=FALSE, countData=FALSE, method, nOTU=300){
    beta_coeff<-c()
    p_time_m1<-c()
    all_fit <- data.frame()
    df_new<-cbind(metadf,df)
    
    options(warn=-1)#Suppress warnings 
    
    OTUnames = colnames(df)
    for(i in 1:nOTU){
      print(colnames(df[i]))
     # browser()
      f<-if(countData) formula(paste(colnames(df[i]), "timepoints + side + age_group + offset(log(library.Size))", sep = "~")) else
        formula(paste(colnames(df[i]), "timepoints", sep = "~"))
      args <- list(fixed = f, random = ~timepoints | Subject_ID_new, data = df_new,
                   control = lmeControl(opt = "optim", maxIter = 1000, msMaxIter = 1000)) 
      
      tryCatch({fit <- do.call('lme', args = args)
      fit.summary <- summary(emmeans(fit, pairwise~timepoints))
      #print(fit.summary)
      #browser()
      tmp <- data.frame(fit.summary$contrasts)
      tmp$organism=colnames(df[i])
      tmp$Method <- 'LME'
      all_fit <- all_fit %>% rbind(tmp)},
      error = function(e) {
        f <- formula(paste(colnames(df[i]), "timepoints", sep = "~"))
        args <- list(f, data = df_new)
        fit <- do.call('lm', args=args)
        fit.summary <- summary(emmeans(fit, pairwise~timepoints))
        #print(fit.summary)
        #browser()
        tmp <- data.frame(fit.summary$contrasts)
        tmp$organism=colnames(df[i])
        tmp$Method <- 'LM'
        all_fit <- all_fit %>% rbind(tmp)
        })
    }
    return(all_fit)}



lme_onlytime_quad <- function(df,metadf,correlation_AR=FALSE, countData=FALSE, method, nOTU=300){
  beta_coeff<-c()
  p_time_m1<-c()
  all_fit <- data.frame()
  df_new<-cbind(metadf,df)
  
  options(warn=-1)#Suppress warnings 
  browser()
  OTUnames = colnames(df)
  for(i in 1:nOTU){
    print(colnames(df[i]))
    f<-if(countData) formula(paste(colnames(df[i]), "timepoints+ offset(log(library.Size))", sep = "~")) else
      formula(paste(colnames(df[i]), "timepoints+timepoints^2", sep = "~"))
    args <- list(fixed = f, random = ~timepoints | Subject_ID_new, data = df_new,
                 control = lmeControl(opt = "optim", maxIter = 1000, msMaxIter = 1000)) 
    
    tryCatch({fit <- do.call('lme', args = args)
    fit.summary <- summary(emmeans(fit, pairwise~timepoints))
    #print(fit.summary)
    #browser()
    tmp <- data.frame(fit.summary$contrasts)
    tmp$organism=colnames(df[i])
    tmp$Method <- 'LME'
    all_fit <- all_fit %>% rbind(tmp)},
    error = function(e) {
      f <- formula(paste(colnames(df[i]), "timepoints+timepoints2", sep = "~"))
      args <- list(f, data = df_new)
      fit <- do.call('lm', args=args)
      fit.summary <- summary(emmeans(fit, pairwise~timepoints))
      #print(fit.summary)
      #browser()
      tmp <- data.frame(fit.summary$contrasts)
      tmp$organism=colnames(df[i])
      tmp$Method <- 'LM'
      all_fit <- all_fit %>% rbind(tmp)
    })
  }
  return(all_fit)}
