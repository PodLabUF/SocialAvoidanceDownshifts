#### ANALYSES FOR EACH TABLE IN THE SOCIAL EXCLUSION MS (CAROLYN DISSERTATION EXPERIMENT 1)####


######################
######################
######################
#     Table 3
######################
######################
######################
###############
library(boot)
library(DHARMa) # Both have model diagnostic tools for LME
library(emmeans) # Helps interpreting LME models
library(ggplot2) # Charting
library(ggpubr)
library(knitr)
library(lmerTest) # Satterthwaite's approximation (p values for LME)
library(MuMIn)
library(nlme)
library(tidyverse) # Data management
library(vcdExtra)

library("tidyverse")    
library("furniture")
library("psych")
library("corrplot")    
library("nortest")
library("lmtest")
library("lme4")
library("optimx")  
library("Hmisc")
library("lsmeans")
library("effects")
library("readxl")
library("gdata") #for interleave
library("dplyr")

#Notes: Phases 1, 2, and 3 are labeled "B-1", "A-2" and "C-3". 
#^That's just so Phase 2 would be the individual contrast in the model summary, 
#along with "None" (the control group, labeled A-None).

######################

dataSet.raw <- read.csv("Exp1-Analysis1.csv")

dataSet.raw$Group <- as.factor(dataSet.raw$Group)
dataSet.raw$Phase <- as.factor(dataSet.raw$Phase)
dataSet.raw$ParticipantID <- as.factor(dataSet.raw$ParticipantID)

dataSet.raw <- dataSet.raw %>%
  filter(complete.cases(.)) %>%
  rename(
    TrialNum = Time.Normal,
    ID = ParticipantID
  )

# Note: this is an observation-level factor (unique for all observations). Its a dicey, last resort move, but has a lot of power to drink up extreme variance so that your error residuals don't have to (i.e., less over dispersion)
#dataSet.raw$obs <- 1:nrow(dataSet.raw)

# group means + standard error
dataSet.raw %>%
  group_by(Group, Phase, TrialNum) %>%
  dplyr::summarize(
    rawMeans = mean(Response),
    se = sd(Response) / sqrt(n())
  ) %>%
  ggplot(aes(x = TrialNum, y = rawMeans, color = Group)) +
  geom_line() +
  geom_errorbar(aes(ymin = rawMeans - se, ymax = rawMeans + se)) +
  geom_vline(xintercept = 60.25) +
  geom_vline(xintercept = 120.25) +
  theme_bw()

######################

RE1.0 = glmer(Response ~ TrialNum * Phase * Group + (1 | ID),
              family  = binomial,
              nAGQ    = 0,
              control = glmerControl(optimizer = "nloptwrap"),
              data    = dataSet.raw)

RE1.1 = glmer(Response ~ TrialNum * Phase * Group + (TrialNum | ID),
              family  = binomial,
              nAGQ    = 0,
              control = glmerControl(optimizer = "nloptwrap"),
              data    = dataSet.raw)

RE1.2 = glmer(Response ~ TrialNum * Phase * Group + (TrialNum + Phase | ID),
              family  = binomial,
              nAGQ    = 0,
              control = glmerControl(optimizer = "nloptwrap"),
              data    = dataSet.raw)

RE1.3 = glmer(Response ~ TrialNum * Phase * Group + (TrialNum * Phase | ID),
              family  = binomial,
              nAGQ    = 0,
              control = glmerControl(optimizer = "nloptwrap"),
              data    = dataSet.raw)

MuMIn::AICc(RE1.0,
            RE1.1,
            RE1.2,
            RE1.3)

# df     AICc
# RE1.0 25 25869.82
# RE1.1 27 20821.38
# RE1.2 34 18768.60
# RE1.3 45 18661.84

#Going with RE1.3

car::Anova(RE1.3)
# Analysis of Deviance Table (Type II Wald chisquare tests)
# 
# Response: Response
# Chisq Df Pr(>Chisq)    
# TrialNum              57.712  1  3.034e-14 ***
#   Phase                 25.204  2  3.365e-06 ***
#   Group                  0.721  3  0.8682639    
# TrialNum:Phase       211.221  2  < 2.2e-16 ***
#   TrialNum:Group        19.467  3  0.0002189 ***
#   Phase:Group           65.278  6  3.785e-12 ***
#   TrialNum:Phase:Group   9.025  6  0.1721784     

summary(RE1.3)
# Generalized linear mixed model fit by maximum likelihood (Adaptive Gauss-Hermite Quadrature,
#                                                           nAGQ = 0) [glmerMod]
# Family: binomial  ( logit )
# Formula: Response ~ TrialNum * Phase * Group + (TrialNum * Phase | ID)
# Data: dataSet.raw
# Control: glmerControl(optimizer = "nloptwrap")
# 
# AIC      BIC   logLik deviance df.resid 
# 18661.7  19043.2  -9285.9  18571.7    35489 
# 
# Scaled residuals: 
#   Min       1Q   Median       3Q      Max 
# -19.5575  -0.1473   0.0000   0.1927  12.0558 
# 
# Random effects:
#   Groups Name              Variance Std.Dev. Corr                         
# ID     (Intercept)       1.537216 1.23985                               
# TrialNum          0.001839 0.04288  -0.55                        
# PhaseB-1          1.253301 1.11951  -0.36  0.35                  
# PhaseC-3          1.279244 1.13104  -0.12 -0.02 -0.03            
# TrialNum:PhaseB-1 0.033717 0.18362   0.02 -0.26 -0.47  0.17      
# TrialNum:PhaseC-3 0.971230 0.98551  -0.23  0.48  0.31 -0.17  0.08
# Number of obs: 35534, groups:  ID, 199
# 
# Fixed effects:
#                             Estimate Std. Error z value Pr(>|z|)    
#(Intercept)                  2.27     0.45       5.06    <.001***
#TrialNum                    -0.05     0.01      -6.62    <.001***
#PhaseB-1                    -2.54     0.46      -5.51    <.001***
#PhaseC-3                    -0.96     1.00      -0.96     .339    
#GroupExt                     1.01     0.67       1.52     .129    
#GroupHigh                   -1.97     0.60      -3.26     .001** 
#GroupLow                    -0.52     0.62      -0.83     .405    
#TrialNum:PhaseB-1            0.25     0.03       8.13    <.001***
#TrialNum:PhaseC-3           -0.42     0.21      -1.98     .048*  
#TrialNum:GroupExt           -0.01     0.01      -1.15     .250    
#TrialNum:GroupHigh           0.03     0.01       3.01     .003** 
#TrialNum:GroupLow            0.01     0.01       0.84     .404    
#PhaseB-1:GroupExt           -0.76     0.69      -1.12     .265    
#PhaseC-3:GroupExt           -6.75     1.31      -5.16     <.001***
#PhaseB-1:GroupHigh           2.30     0.62       3.69     <.001***
#PhaseC-3:GroupHigh           1.18     1.17       1.01      .314   
#PhaseB-1:GroupLow            0.67     0.64       1.05      .292    
#PhaseC-3:GroupLow           -0.43     1.27      -0.34      .732    
#TrialNum:PhaseB-1:GroupExt  -0.01     0.04      -0.33      .744    
#TrialNum:PhaseC-3:GroupExt   0.65     0.26       2.52      .012*  
#TrialNum:PhaseB-1:GroupHigh -0.06     0.04      -1.32      .188    
#TrialNum:PhaseC-3:GroupHigh  0.55     0.26       2.15      .032*  
#TrialNum:PhaseB-1:GroupLow  -0.02     0.04      -0.51      .611    
#TrialNum:PhaseC-3:GroupLow   0.40     0.27       1.45      .148   

oddsModel1 <- exp(fixef(RE1.3))
# (Intercept)***               TrialNum***                 PhaseB-1***
# 9.67                         0.95                        0.08
# PhaseC-3                     GroupExt                    GroupHigh** 
# 0.38                         2.75                        0.14
# GroupLow                     TrialNum:PhaseB-1***        TrialNum:PhaseC-3*
# 0.60                         1.28                        0.66 
# TrialNum:GroupExt            TrialNum:GroupHigh**        TrialNum:GroupLow 
# 0.99                         1.03                        1.01
# PhaseB-1:GroupExt            PhaseC-3:GroupExt***        PhaseB-1:GroupHigh*** 
# 0.47                         1.17E-3                     9.98
# PhaseC-3:GroupHigh           PhaseB-1:GroupLow           PhaseC-3:GroupLow 
# 3.25                         1.96                        0.65
# TrialNum:PhaseB-1:GroupExt   TrialNum:PhaseC-3:GroupExt* TrialNum:PhaseB-1:GroupHigh 
# 0.99                         1.92                        0.94
# TrialNum:PhaseC-3:GroupHigh* TrialNum:PhaseB-1:GroupLow  TrialNum:PhaseC-3:GroupLow 
# 1.74                         0.98                        1.49 

probModel1 <- plogis(fixef(RE1.3))
# (Intercept)***               TrialNum***                 PhaseB-1*** 
# 0.91                         0.49                        0.07
# PhaseC-3                     GroupExt                    GroupHigh** 
# 0.28                         0.73                        0.12 
# GroupLow                     TrialNum:PhaseB-1***        TrialNum:PhaseC-3* 
# 0.37                         0.56                        0.40
# TrialNum:GroupExt            TrialNum:GroupHigh**        TrialNum:GroupLow 
# 0.50                         0.51                        0.50
# PhaseB-1:GroupExt            PhaseC-3:GroupExt***        PhaseB-1:GroupHigh*** 
# 0.32                         1.17E-3                     0.91
# PhaseC-3:GroupHigh           PhaseB-1:GroupLow           PhaseC-3:GroupLow 
# 0.76                         0.66                        0.39
# TrialNum:PhaseB-1:GroupExt   TrialNum:PhaseC-3:GroupExt* TrialNum:PhaseB-1:GroupHigh 
# 0.50                         0.66                        0.49
# TrialNum:PhaseC-3:GroupHigh* TrialNum:PhaseB-1:GroupLow  TrialNum:PhaseC-3:GroupLow 
# 0.64                         0.49                        0.60 

#########Visualizing model predictions
Model1Final <- RE1.3

dataSet.raw$pred = plogis(predict((Model1Final)))

dataSet.raw %>%
  group_by(Group, TrialNum) %>%
  dplyr::summarize(predMean = mean(pred),
                   se   = sd(pred)/sqrt(n())) %>%
  ggplot(aes(x = TrialNum, y = predMean, color=Group)) +
  geom_line() +
  geom_errorbar(aes(ymin = predMean - se, ymax = predMean + se))+
  geom_vline(xintercept = 60.25)+
  geom_vline(xintercept = 120.25)+
  theme_bw()

write.csv(dataSet.raw,"/Desktop/Pred.csv")



######################
######################
######################
#     Table 4
######################
######################
######################


#### KEEP SA AS NUMERIC VARIABLE compare SA vs Other Measures vs Updating ######
data <- read.csv("~/Downloads/SAxOtherxUpdating.csv")
str(data)
data$Trial <- as.factor(data$Trial)

model2 = lmer(Avoidance ~ SocialAnxietyNum * Trial * Sex + (1|ID) , 
              data = data)
summary(model2)

######################
######################
######################
#     Table 5
######################
######################
######################

#### RESURGENCE BETWEEN GROUPS BUT KEEP SA NUMERIC ###
Data<-read.csv("~/Library/CloudStorage/OneDrive-UniversityofFlorida/Social Avoidance Study/RL_Resurgence.csv") 
Data$ParticipantCount <- as.factor(Data$ParticipantCount)
Data$Group <- as.factor(Data$Group)
View(Data)

r_model = lmer(Resurgence ~ Group * SocialAnxietyNum * Sex + (1|ParticipantCount),
               data    = Data)
summary(r_model)

######################
######################
######################
#     Table 6
######################
######################
######################

########KEEP SA AS NUMERIC VARIABLE compare SA vs Other Measures ######

data <- read.csv("~/Downloads/SA vs Other.csv")
str(data)
model = lm(SocialAnxietyNum ~ Depression + RejectionSensitivity + NeedThreat + SocialSupport, 
           data = data,
           family = gaussian)
summary(model)
