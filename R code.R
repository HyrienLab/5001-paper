
#########################################################################################
######  PLOT BY TYPE OF VARIANT AND BY SUBTYPE OF VOC AND IMPUTED DATA BY REGION ########
#########################################################################################
shift_by_country <- 'no'
Region_MI <- df_all$REGION
unique_Region_MI <- unique(Region_MI)
Region_num_MI <- matrix(0,n,1)
Region_num_MI[Region_MI == unique_Region_MI[1]] <- 1.23 # United States
Region_num_MI[Region_MI == unique_Region_MI[2]] <- 0.99 # Mexico & South America
Region_num_MI[Region_MI == unique_Region_MI[3]] <- 0.735 # Africa
ylim = c(0.735,1.5) 
Country_MI <- df_all$COUNTRY
unique_Country_MI <- unique(Country_MI)
Country_num_MI <- matrix(0,n,1)
Country_num_MI[Country_MI == unique_Country_MI[1]] <- 0 # USA
Country_num_MI[Country_MI == unique_Country_MI[2]] <- 1/4 # Peru
Country_num_MI[Country_MI == unique_Country_MI[4]] <- 0/4 # Brazil
Country_num_MI[Country_MI == unique_Country_MI[9]] <- 2/4 # Argentina
Country_num_MI[Country_MI == unique_Country_MI[10]] <- -1/4 # Mexico
Country_num_MI[Country_MI == unique_Country_MI[8]] <- 0/5 # South Africa
Country_num_MI[Country_MI == unique_Country_MI[3]] <- -1/5 # Malawi
Country_num_MI[Country_MI == unique_Country_MI[5]] <- 1/5 # Botswana
Country_num_MI[Country_MI == unique_Country_MI[6]] <- -2/5 # Zambia
Country_num_MI[Country_MI == unique_Country_MI[7]] <- 2/5 # Zimbabwe
if (shift_by_country=='no'){
  Country_num_MI <- 0*Country_num_MI 
}
Date_MI <- df_all$ENRDT.y
LastDate_MI <- df_all$MAXVISDT
max(LastDate_MI[is.na(LastDate_MI)==FALSE])

Time_start_MI <- Date_MI
Time_end_MI <- Time_start_MI 
Region_MI = as.numeric(Region_num_MI)
Region_scatter_MI <- Region_MI + Country_num_MI + 0.20*runif(n, min = 0, max = 1) #0.8
# check results
cbind(df_all$COUNTRY,Region_scatter_MI)[c(500:950),]
Variant_Imputed <- MI_simu(Proba= cbind(PredBeta,PredDelta,PredLambda,PredGamma,PredOmicron,PredUnamed,PredNamed),
                           Status=cbind(Beta,Delta,Lambda,Gamma,Omicron,Unnamed,Named))  
Beta_Imputed <- Variant_Imputed[,1]
Delta_Imputed <- Variant_Imputed[,2]
Lambda_Imputed <- Variant_Imputed[,3]
Gamma_Imputed <- Variant_Imputed[,4]
Omicron_Imputed <- Variant_Imputed[,5]
Unnamed_Imputed <- Variant_Imputed[,6]
Named_Imputed <- Variant_Imputed[,7]

n <- length(df_all[,1])

Ind_1_7 <- c(1:7)
Lineage <- matrix(0,n,1)
for (i in c(1:n)){
  Lineage[i] =  sum(Variant_Imputed[i,]*Ind_1_7)
}
n_lineage <- length(unique(Lineage))
library(RColorBrewer)
color_lineage0_variants_MI <- c("#53B400", "#A58AFF", "#00C094", "#00B6EB", "#FB61D7", "#F8766D", "#C49A00")
color_lineage0_variants_MI <- alpha(color_lineage0_variants_MI,1)
color_lineage  <- color_lineage0_variants_MI[Lineage]
color_lineage_transp <- alpha(color_lineage,0.999)
col_lines <- alpha('grey80',0.25)
par(bg = 'white')
xlim_MI  = as.Date(c("2020-05-2", "2022-05-1"))
par(mfrow=c(1,1))

pch0 <- c(21,16)
pch_index <- rowSums(cbind(Beta,Delta,Lambda,Gamma,Omicron,Unnamed,Named))
pch_index[is.na(pch_index)==TRUE] <- 2
table(pch_index)
color_lineage_bg <- color_lineage
color_lineage_bg[pch_index==2] <- NA

shift = c(0,0.1)
PCH = c(21,22,23,24,21,22,23)
plot(Time_start_MI[pch_index==1],
     Region_scatter_MI[pch_index==1], 
     pch = PCH[Lineage[pch_index==1]] , 
     cex = 1, 
     frame.plot = FALSE ,
     xlab = 'Date' , ylab = ' ' , yaxt='n' ,   
     ylim = ylim, 
     xlim=xlim_MI,
     col = color_lineage[pch_index==1] ,  
     bg= color_lineage_transp[pch_index==1],  
     lwd=0.5)

lines(Time_start_MI[pch_index==2],
      Region_scatter_MI[pch_index==2], 
      pch = PCH[Lineage[pch_index==2]] , 
      cex = 1,
      col = color_lineage[pch_index==2], 
      lwd=1.2,
      type = 'p')

yline1 <- 0.9625
lines(as.Date(c("2020-07-15", "2022-05-1")),c(yline1,yline1),type = 'l', lty = 2 , col = 'grey45')
yline2 <- 1.22
lines(as.Date(c("2020-07-15", "2022-05-1")),c(yline2,yline2),type = 'l', lty = 2 , col = 'grey45')
font <- 0.9
text(x=as.Date(c("2020-06-1")),y= 0.81,"Southern Africa",srt=90 , cex = 1.025, font = font)
text(x=as.Date(c("2020-06-1")),y= 1.09,"Latin America",srt=90, cex = 1.025, font = font)
text(x=as.Date(c("2020-06-1")),y= 1.33,"USA",srt=90, cex = 1.025, font = font)









################################################################################
####    Plot distribution of the duration of viral shedding by Variant      ####
################################################################################


t1 <- df_all$first.clearance.lft.int
t2 <- df_all$first.clearance.rt.int
xlab <- paste0('Shedding Duration (in days)')
main <- paste0('Distribution of shedding duration (in days)')
t2[t2==Inf] <- 1000
n_quantiles <- 49
N_imput <- 5
p = N_imput 

Res_Estimates_Unnamed <- matrix(0,n_quantiles,p)
Res_Estimates_Delta <- matrix(0,n_quantiles,p)
Res_Estimates_Beta <- matrix(0,n_quantiles,p)
Res_Estimates_Gamma <- matrix(0,n_quantiles,p)
Res_Estimates_Lambda <- matrix(0,n_quantiles,p)
Res_Estimates_Omicron <- matrix(0,n_quantiles,p)
Res_Estimates_Named <- matrix(0,n_quantiles,p)
  
P <- c(1:n_quantiles)/(n_quantiles+1)
n_quantiles_cumul <- length(P)
Res_SE_Boot   <- matrix(0,n_quantiles_cumul,p)
n <- length(t1)
B <- 0
  for (k in c(1:n_quantiles_cumul)){
    for (j in c(1:N_imput)){
      Variant_Imputed <- MI_simu(Proba= cbind(PredBeta,PredDelta,PredLambda,PredGamma,PredOmicron,PredUnamed,PredNamed),
                                 Status=cbind(Beta,Delta,Lambda,Gamma,Omicron,Unnamed,Named))  
      Beta_Imputed <- Variant_Imputed[,1]
      Delta_Imputed <- Variant_Imputed[,2]
      Lambda_Imputed <- Variant_Imputed[,3]
      Gamma_Imputed <- Variant_Imputed[,4]
      Omicron_Imputed <- Variant_Imputed[,5]
      Unnamed_Imputed <- Variant_Imputed[,6]
      Named_Imputed <- Variant_Imputed[,7]
      t1_Unnamed <- t1[Unnamed_Imputed == 1]
      t2_Unnamed <- t2[Unnamed_Imputed == 1]
      t1_Delta <- t1[Delta_Imputed == 1]
      t2_Delta <- t2[Delta_Imputed == 1]
      t1_Beta <- t1[Beta_Imputed == 1]
      t2_Beta <- t2[Beta_Imputed == 1]
      t1_Gamma <- t1[Gamma_Imputed == 1]
      t2_Gamma <- t2[Gamma_Imputed == 1]
      t1_Lambda <- t1[Lambda_Imputed == 1]
      t2_Lambda <- t2[Lambda_Imputed == 1]
      t1_Omicron <- t1[Omicron_Imputed == 1]
      t2_Omicron <- t2[Omicron_Imputed == 1]
      t1_Named <- t1[Named_Imputed == 1]
      t2_Named <- t2[Named_Imputed == 1]  
      
      model <- ctqr(Surv(t1_Unnamed,t2_Unnamed, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25))
      Res_Estimates_Unnamed[k,j] <- model$coefficients
      print(Res_Estimates_Unnamed[k,j])
      
      model <- ctqr(Surv(t1_Delta,t2_Delta, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25) ,na.rm=TRUE)
      Res_Estimates_Delta[k,j] <- model$coefficients
      print(Res_Estimates_Delta[k,j])
      
      model <- ctqr(Surv(t1_Beta,t2_Beta, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25))
      Res_Estimates_Beta[k,j] <- model$coefficients
      print(Res_Estimates_Beta[k,j])
      
      model <- ctqr(Surv(t1_Gamma,t2_Gamma, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25))
      Res_Estimates_Gamma[k,j] <- model$coefficients
      print(Res_Estimates_Gamma[k,j])  
      
      model <- ctqr(Surv(t1_Lambda,t2_Lambda, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25)) 
      Res_Estimates_Lambda[k,j] <- model$coefficients
      print(Res_Estimates_Lambda[k,j])
      
      model <- ctqr(Surv(t1_Omicron,t2_Omicron, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25)) 
      Res_Estimates_Omicron[k,j] <- model$coefficients
      print(Res_Estimates_Omicron[k,j])  
      
      model <- ctqr(Surv(t1_Named,t2_Named, type = "interval2") ~ 1, p = P[k],
                    control = ctqr.control(tol = 1e-08, maxit = 10000, a = 0.5, b = 1.25)) 
      Res_Estimates_Named[k,j] <- model$coefficients
      print(Res_Estimates_Named[k,j])
    }
}
Res_Estimates_Unnamed <- rowSums(Res_Estimates_Unnamed)/N_imput
Res_Estimates_Delta   <- rowSums(Res_Estimates_Delta)/N_imput
Res_Estimates_Beta    <- rowSums(Res_Estimates_Beta)/N_imput
Res_Estimates_Gamma   <- rowSums(Res_Estimates_Gamma)/N_imput
Res_Estimates_Lambda  <- rowSums(Res_Estimates_Lambda)/N_imput
Res_Estimates_Omicron <- rowSums(Res_Estimates_Omicron)/N_imput
Res_Estimates_Named   <- rowSums(Res_Estimates_Named)/N_imput
n <- 150
Res = matrix(NA,n,7)
for (i in c(1:n)){
  Res[i,1] <- Res_Estimates_Unnamed[1+round(48*runif(1,0,1))]
  Res[i,2] <- Res_Estimates_Delta[1+round(48*runif(1,0,1))]
  Res[i,3] <- Res_Estimates_Beta[1+round(48*runif(1,0,1))]
  Res[i,4] <- Res_Estimates_Gamma[1+round(48*runif(1,0,1))]
  Res[i,5] <- Res_Estimates_Lambda[1+round(48*runif(1,0,1))]
  Res[i,6] <- Res_Estimates_Omicron[1+round(48*runif(1,0,1))]
  Res[i,7] <- Res_Estimates_Named[1+round(48*runif(1,0,1))]
}
dim(Res)
df_simu_shed_duration <- data.frame(shedding_duration = c(Res[,1],Res[,2],Res[,3],Res[,4],Res[,5],Res[,6],Res[,7]),
                                    Variant = factor(c(matrix('Unnamed',n,1),matrix('Delta',n,1),matrix('Beta',n,1),matrix('Gamma',n,1),matrix('Lambda',n,1),matrix('Omicron',n,1),matrix('Named',n,1))))

df_simu_shed_duration$Variant <- factor(df_simu_shed_duration$Variant,levels = c('Unnamed', 'Named', 'Beta' ,'Gamma', 'Lambda','Delta', 'Omicron'))
df_simu_shed_duration$Variant
levels(df_simu_shed_duration$Variant)[levels(df_simu_shed_duration$Variant) == 'Unnamed'] <- "Ancestral"
levels(df_simu_shed_duration$Variant)[levels(df_simu_shed_duration$Variant) == 'Named'] <- "Other VOI/VOC"
df_simu_shed_duration$Variant

p_meds1 <- data.frame(
  med = signif(c(Res_Estimates_Unnamed[c(length(Res_Estimates_Unnamed)+1)/2],
                 Res_Estimates_Named[c(length(Res_Estimates_Named)+1)/2],
                 Res_Estimates_Beta[c(length(Res_Estimates_Beta)+1)/2],
                 Res_Estimates_Delta[c(length(Res_Estimates_Delta)+1)/2],
                 Res_Estimates_Gamma[c(length(Res_Estimates_Gamma)+1)/2],
                 Res_Estimates_Lambda[c(length(Res_Estimates_Lambda)+1)/2],
                 Res_Estimates_Omicron[c(length(Res_Estimates_Omicron)+1)/2]),3),
  Variant = c('Ancestral','Other VOI/VOC','Beta','Delta','Gamma','Lambda','Omicron'))

C1 <- c('median = ','','','','','','')
C11 <- c('         n = ','','','','','','')
C2 <- c('  ','',' ','','','','')
ggplot(data=df_simu_shed_duration,
            aes(x = Variant, y = shedding_duration, color=factor(Variant))) +
  geom_jitter(width = 0.1, height = 0, alpha = 0.5, size = 1.5) +
  geom_text(data = p_meds1, 
            aes(x = Variant, y = c(42+c(9.65,9.65,9.65,9.65,9.65,9.65,9.65)), label = paste0(C1,med,C2)), 
            size = 5, vjust = -1.5,color='grey50') +
  labs(color = "Variant") +
  geom_boxplot(width = .125 , outlier.shape = NA , fill=NA , color = 'grey20') +
  geom_violin(color = "grey40" , fill=NA) +
  theme_bw()+ 
  ylim(0,60)+
  theme(axis.title = element_text(size = 13),  
        axis.text = element_text(size = 13),   
        plot.title = element_text(size = 16),
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 13),
        legend.position = "none") + 
  xlab('') + 
  ylab('Shedding duration (days)') +
  ggtitle('Distribution of shedding duration in subjects with mild symptoms, by variant')


#########################################################################################
######  PLOT BY TYPE OF VARIANT AND BY SUBTYPE OF VOC AND IMPUTED DATA BY REGION ########
#########################################################################################
MI_simu <- function(Proba,Status){
  n_cat <- length(Proba[1,])
  n <-length(Proba[,1])
  Proba_temp <- Proba
  Pred <- matrix(-999,n,n_cat)
  for (k in c(1:n_cat)){
    Proba_temp[Status[,k]==1,k] <- 1
    Proba_temp[Status[,k]==0,k] <- 0
    Proba_temp[is.na(Proba[,k])==TRUE,k] <- 0
  } 
  for  (i in c(1:n)){
    Pred[i,] <- t(rmultinom(1, 1,Proba_temp[i,]))
    if (is.na(sum(Proba[i,]))==TRUE){
      Pred[i,] <- Pred[i,]*NA
    }
  }  
  return(Pred)
}

########################################################################
#### Association between predictors and duration of viral shedding  ####
####                     Multiple (variant) imputation              ####
########################################################################
library('ctqr')
output_MI_Rubin <- function(Theta,SE_matrix,List_var){
  m_imput = length(Theta[,1])
  n_par = length(Theta[1,])
  Point_estimate <- matrix(0,1,n_par)
  B_variance_term <- matrix(0,1,n_par)
  W_variance_term <- matrix(0,1,n_par)
  SE_overall <- matrix(0,1,n_par)
  T_stats <- matrix(0,1,n_par)
  P_values <- matrix(0,1,n_par)
  CI_Lower <- matrix(0,1,n_par)
  CI_Upper <- matrix(0,1,n_par)
  for (k in c(1:n_par)){
    Point_estimate[k] <- mean(Theta[,k])
    B_variance_term[k] <- var(Theta[,k])
    W_variance_term[k] <- mean(SE_matrix[,k]^2)
    SE_overall[k] <- sqrt(B_variance_term[k]+W_variance_term[k])
    T_stats[k] <- Point_estimate[k]/SE_overall[k]
    P_values[k] <- 2*pnorm(-abs(T_stats[k]),0,1)
    CI_Lower[k] <- Point_estimate[k] - 1.96*SE_overall[k]
    CI_Upper[k] <- Point_estimate[k] + 1.96*SE_overall[k]
  }
  Outputs <- rbind(Point_estimate,P_values,B_variance_term,W_variance_term,SE_overall,T_stats,CI_Lower,CI_Upper)
  colnames(Outputs) <- List_var
  rownames(Outputs) <- c('Estimates','p-value','B','W','SE','t-stat','95% CI lower','95% CI upper')
  return(Outputs)
  return()
}

List_var = c("(Intercept)",
             "ENRGR1Group 2 - mild symptoms, not hospitalized",
             "ENRGR1Group 3 - hospitalized",
             "REGIONMexico & South America",
             "REGIONUnited States",
             "SEX",
             "VACCINE",
             "MHANY" ,
             "MHHIV",
             "MHDIAB",
             "MHHYPER",
             "MHCKD",
             "MHCEA",
             "MHISD",
             "SMOKENOW",
             "AGE",
             "AGE2",
             "BMI",
             "Named_Imputed",
             "Beta_Imputed",
             "Gamma_Imputed",
             "Lambda_Imputed",
             "Delta_Imputed",
             "Omicron_Imputed"   
)
n_quantiles <- 1
P0 <- 0.5
N_imput <- 10
P <- matrix(P0,1,N_imput)
n_quantiles_cumul <- length(P)
p = length(List_var)
Res_Estimates <- matrix(0,n_quantiles_cumul,p)
colnames(Res_Estimates) <- List_var
Res_SE_Boot   <- matrix(0,n_quantiles_cumul,p)
n <- length(t1)
B <- 3

for (k in c(1:N_imput)){
  Mat_PredAllVariant <- cbind(PredBeta,PredDelta,PredLambda,PredGamma,PredOmicron,PredUnamed,PredNamed)
  Mat_Variant <- cbind(Beta,Delta,Lambda,Gamma,Omicron,Unnamed,Named)
  Variant_Imputed <- MI_simu( Proba= Mat_PredAllVariant , Status=Mat_Variant )
  Beta_Imputed <- Variant_Imputed[,1]
  Delta_Imputed <- Variant_Imputed[,2]
  Lambda_Imputed <- Variant_Imputed[,3]
  Gamma_Imputed <- Variant_Imputed[,4]
  Omicron_Imputed <- Variant_Imputed[,5]
  Unnamed_Imputed <- Variant_Imputed[,6]
  Named_Imputed <- Variant_Imputed[,7]
  non_Omicron_Imputed <- 1 - Omicron_Imputed
  
  # Fit model
  model <- 0
  model <- ctqr(Surv(t1 ,t2 , type = "interval2") 
                ~  ENRGR1   
                + REGION 
                + SEX 
                + VACCINE 
                + MHANY  + MHHIV  + MHDIAB  + MHHYPER  + MHCKD  + MHCEA  + MHISD 
                + SMOKENOW 
                + AGE  + AGE2 
                + BMI 
                + Named_Imputed  + Beta_Imputed  + Gamma_Imputed  + Lambda_Imputed  + Delta_Imputed  + Omicron_Imputed 
                , p = P[k] 
  )
  
  Res_Estimates[k,] <- model$coefficients
  print(Res_Estimates)
  
  Res_b <- matrix(0,B,p)
  # Bootstrap
  for (b in c(1:B)){
    print(c(k,b))
    Ind_b <- sample(c(1:n), size = n, replace = TRUE, prob = NULL)
    model_b <- ctqr(Surv(t1[Ind_b],t2[Ind_b], type = "interval2") 
                    ~  ENRGR1[Ind_b]   
                    + REGION[Ind_b] 
                    + SEX[Ind_b] 
                    + VACCINE[Ind_b]  
                    + MHANY[Ind_b]  + MHHIV[Ind_b]  + MHDIAB[Ind_b]  + MHHYPER[Ind_b]  + MHCKD[Ind_b]  + MHCEA[Ind_b]  + MHISD[Ind_b] 
                    + SMOKENOW[Ind_b] 
                    + AGE[Ind_b]  + AGE2[Ind_b] 
                    + BMI[Ind_b] 
                    + Named_Imputed[Ind_b]  + Beta_Imputed[Ind_b]  + Gamma_Imputed[Ind_b]  + Lambda_Imputed[Ind_b]  + Delta_Imputed[Ind_b]  + Omicron_Imputed[Ind_b] 
                    , p = P[k] 
    )
    
    Res_b[b,] <- model_b$coefficients
    print(Res_b[c(1:b),])
  }
  COV_k <- cov(Res_b[c(1:B),])
  Res_SE_Boot[k,c(1:p)] <- sqrt(diag(COV_k))
}
# Processing Results Using Rubin's rules
output_MI_Rubin(Theta = Res_Estimates[c(1:N_imput),],SE_matrix =  Res_SE_Boot[c(1:N_imput),], List_var)




###############################################################################
#                          PEAK VIRAL LOAD OVER TIME                          #
###############################################################################
library('tidymv')
list_plot_smooths <- list()
df_all$Region <- df_all$REGION_factor
gam_pkVL <- gam(peak.log10vl~  s(Time,k=15,by=Region) ,data=df_all[is.na(df_all$peak.log10vl)==FALSE,],family = gaussian)
summary(gam_pkVL)
list_plot_smooths[[1]] <- plot_smooths(
  model = gam_pkVL,
  series = Time,
  series_length = 150,
  comparison = Region) +
  xlim(100, 600)+ 
  ylim(-1.5, 6.5) +
  theme_light()+
  labs(
    x = "Number of days since July 20, 2020",
    y = "log10(peak viral load)",
    title = "Log10 of peak viral load, by region"
  ) +
  scale_x_continuous(breaks = c(100,200,300,400,500,600))+
  theme(legend.position = "bottom",
        axis.title = element_text(size = 13),  # Adjust axis title font size
        axis.text = element_text(size = 13),   # Adjust axis tick label font size
        plot.title = element_text(size = 13),
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 13),
        plot.subtitle = element_text(size = 13)) +   
  ylab('log10 peak viral load (copies per mL)') +
  labs(title = "Mean log10 peak viral load (copies per mL)",
       subtitle = "versus number of days since July 20, 2020, by region")




##########################################################################################
#                                SUPPLEMENTARY FIGURES                                   #
##########################################################################################

ind_plot = 0
List_gam_plot_2 = list()
# Beta Predictions
K = 50
gam_predBeta <- gam(Beta.norm.x ~  s(Time,k=K) ,data=df_all,family = binomial , se.fit = TRUE)
summary(gam_predBeta)
List_gam_plot[[5]] <- plot_smooths(
  model = gam_predBeta,
  series = Time,
  series_length = 50,
  facet_terms='All regions'
) + 
  ylab('Probability of Beta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predBeta , color_line = 'grey35',title = 'Beta - All three regions')

gam_predBeta <- gam(Beta.norm.x ~  s(Time,k=K) ,data=df_all_AFR,family = binomial)
summary(gam_predBeta)
List_gam_plot[[6]] <- plot_smooths(
  model = gam_predBeta,
  series = Time,
  series_length = 50,
  facet_terms='sub-Saharan Africa'
) + 
  ylab('Probability of Beta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predBeta , color_line = 'green',title = 'Beta - Southern Africa')

gam_predBeta <- gam(Beta.norm.x ~  s(Time,k=K) ,data=df_all_MSA,family = binomial)
summary(gam_predBeta)
List_gam_plot[[7]] <- plot_smooths(
  model = gam_predBeta,
  series = Time,
  series_length = 50,
  facet_terms='Mexico & South America'
) + 
  ylab('Probability of Beta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predBeta , color_line = 'orange',title = 'Beta - Latin America')

gam_predBeta <- gam(Beta.norm.x ~  s(Time,k=K) ,data=df_all_USA,family = binomial)
summary(gam_predBeta)
List_gam_plot[[8]] <- plot_smooths(
  model = gam_predBeta,
  series = Time,
  series_length = 50,
  facet_terms='United States of America'
) + 
  ylab('Probability of Beta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) 
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predBeta , color_line = 'blue',title = 'Beta - USA')

# Gamma Predictions
gam_predGamma <- gam(Gamma.norm.x ~  s(Time,k=K) ,data=df_all,family = binomial)
summary(gam_predGamma)
List_gam_plot[[9]] <- plot_smooths(
  model = gam_predGamma,
  series = Time,
  series_length = 50,
  facet_terms='All regions'
) + 
  ylab('Probability of Gamma') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predGamma , color_line = 'grey35',title = 'Gamma - All three regions')

gam_predGamma <- gam(Gamma.norm.x ~  s(Time,k=50) ,data=df_all_AFR,family = binomial)
summary(gam_predGamma)
List_gam_plot[[10]] <- plot_smooths(
  model = gam_predGamma,
  series = Time,
  series_length = 50,
  facet_terms='sub-Saharan Africa'
) + 
  ylab('Probability of Gamma') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predGamma , color_line = 'green',title = 'Gamma - Southern Africa')

gam_predGamma <- gam(Gamma.norm.x ~  s(Time,k=50) ,data=df_all_MSA,family = binomial)
summary(gam_predGamma)
List_gam_plot[[11]] <- plot_smooths(
  model = gam_predGamma,
  series = Time,
  series_length = 50,
  facet_terms='Mexico & South America'
) + 
  ylab('Probability of Gamma') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predGamma , color_line = 'orange',title = 'Gamma - Latin America')

gam_predGamma <- gam(Gamma.norm.x ~  s(Time,k=50) ,data=df_all_USA,family = binomial)
summary(gam_predGamma)
List_gam_plot[[12]] <- plot_smooths(
  model = gam_predGamma,
  series = Time,
  series_length = 50,
  facet_terms='United States of America'
) + 
  ylab('Probability of Gamma') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) 
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predGamma , color_line = 'blue',title = 'Gamma - USA')


# Lambda Predictions
gam_predLambda <- gam(Lambda.norm.x ~  s(Time,k=50) ,data=df_all,family = binomial)
summary(gam_predLambda)
List_gam_plot[[13]] <- plot_smooths(
  model = gam_predLambda,
  series = Time,
  series_length = 50,
  facet_terms='All regions'
) + 
  ylab('Probability of Lambda') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predLambda , color_line = 'grey35',title = 'Lambda - All three regions')

gam_predLambda <- gam(Lambda.norm.x ~  s(Time,k=50) ,data=df_all_AFR,family = binomial)
summary(gam_predLambda)
List_gam_plot[[14]] <- plot_smooths(
  model = gam_predLambda,
  series = Time,
  series_length = 50,
  facet_terms='sub-Saharan Africa'
) + 
  ylab('Probability of Lambda') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predLambda , color_line = 'green',title = 'Lambda - Southern Africa')

gam_predLambda <- gam(Lambda.norm.x ~  s(Time,k=50) ,data=df_all_MSA,family = binomial)
summary(gam_predLambda)
List_gam_plot[[15]] <- plot_smooths(
  model = gam_predLambda,
  series = Time,
  series_length = 50,
  facet_terms='Mexico & South America'
) + 
  ylab('Probability of Lambda') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predLambda , color_line = 'orange',title = 'Lambda - Latin America')

gam_predLambda <- gam(Lambda.norm.x ~  s(Time,k=50) ,data=df_all_USA,family = binomial)
summary(gam_predLambda)
List_gam_plot[[16]] <- plot_smooths(
  model = gam_predLambda,
  series = Time,
  series_length = 50,
  facet_terms='United States of America'
) + 
  ylab('Probability of Lambda') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) 
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predLambda , color_line = 'blue',title = 'Lambda - USA')


# Delta Predictions
gam_predDelta <- gam(Delta.norm.x ~  s(Time,k=50) ,data=df_all,family = binomial)
summary(gam_predDelta)
List_gam_plot[[17]] <- plot_smooths(
  model = gam_predDelta,
  series = Time,
  series_length = 50,
  facet_terms='All regions'
) + 
  ylab('Probability of Delta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predDelta , color_line = 'grey35',title = 'Delta - All three regions')

gam_predDelta <- gam(Delta.norm.x ~  s(Time,k=50) ,data=df_all_AFR,family = binomial)
summary(gam_predDelta)
List_gam_plot[[18]] <- plot_smooths(
  model = gam_predDelta,
  series = Time,
  series_length = 50,
  facet_terms='sub-Saharan Africa'
) + 
  ylab('Probability of Delta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predDelta , color_line = 'green',title = 'Delta - Southern Africa')

gam_predDelta <- gam(Delta.norm.x ~  s(Time,k=50) ,data=df_all_MSA,family = binomial)
summary(gam_predDelta)
List_gam_plot[[19]] <- plot_smooths(
  model = gam_predDelta,
  series = Time,
  series_length = 50,
  facet_terms='Mexico & South America'
) + 
  ylab('Probability of Delta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predDelta , color_line = 'orange',title = 'Delta - Latin America')

gam_predDelta <- gam(Delta.norm.x ~  s(Time,k=50) ,data=df_all_USA,family = binomial)
summary(gam_predDelta)
List_gam_plot[[20]] <- plot_smooths(
  model = gam_predDelta,
  series = Time,
  series_length = 50,
  facet_terms='United States of America'
) + 
  ylab('Probability of Delta') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) 
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predDelta , color_line = 'blue',title = 'Delta - USA')

# Omicron Predictions
gam_predOmicron <- gam(Omicron.norm.x ~  s(Time,k=50) ,data=df_all,family = binomial)
summary(gam_predOmicron)
List_gam_plot[[21]] <- plot_smooths(
  model = gam_predOmicron,
  series = Time,
  series_length = 50,
  facet_terms='All regions'
) + 
  ylab('Probability of Omicon') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predOmicron , color_line = 'grey35',title = 'Omicron - All three regions')

gam_predOmicron <- gam(Omicron.norm.x ~  s(Time,k=50) ,data=df_all_AFR,family = binomial)
summary(gam_predOmicron)
List_gam_plot[[22]] <- plot_smooths(
  model = gam_predOmicron,
  series = Time,
  series_length = 50,
  facet_terms='sub-Saharan Africa'
) + 
  ylab('Probability of Omicon') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predOmicron , color_line = 'green',title = 'Omicron - Southern Africa')

gam_predOmicron <- gam(Omicron.norm.x ~  s(Time,k=50) ,data=df_all_MSA,family = binomial)
summary(gam_predOmicron)
List_gam_plot[[23]] <- plot_smooths(
  model = gam_predOmicron,
  series = Time,
  series_length = 50,
  facet_terms='Mexico & South America'
) + 
  ylab('Probability of Omicon') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predOmicron , color_line = 'orange',title = 'Omicron - Latin America')

gam_predOmicron <- gam(Omicron.norm.x ~  s(Time,k=50) ,data=df_all_USA,family = binomial)
summary(gam_predOmicron)
List_gam_plot[[24]] <- plot_smooths(
  model = gam_predOmicron,
  series = Time,
  series_length = 50,
  facet_terms='United States of America'
) + 
  ylab('Probability of Omicon') +
  theme_bw() + 
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) 
ylim(-0.05,1)

ind_plot = ind_plot+1 
List_gam_plot_2[[ind_plot]] = plot_GAM(df = df_all,gam_pred = gam_predOmicron , color_line = 'blue',title = 'Omicron - USA')


grid.arrange(grobs =  List_gam_plot,ncol=4)
grid.arrange(grobs =  List_gam_plot_2,ncol=4)   



