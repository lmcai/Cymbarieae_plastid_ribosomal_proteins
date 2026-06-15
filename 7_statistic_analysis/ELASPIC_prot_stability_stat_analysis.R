library(lme4)
library(lmerTest)
library(dplyr)

###########################
#I. Natural proteins
###########################

#Summed total impact
y=read.csv('/Users/limingcai/Downloads/2025_Cymbarieae_RNA_editing/Palash_elaspic_result/elaspic_resultsv1_outgroup_to_ingroup_filtered.csv')
y$protein_prefix <- gsub("\\d+$", "", y$protein)

#1. rpl vs pls
wilcox.test(y$ddg_sum[y$protein_prefix=='rpl'], mu = 0, alternative = "greater")
#
#	Wilcoxon signed rank test with continuity correction

#data:  y$ddg_sum[y$protein_prefix == "rpl"]
#V = 582146, p-value < 2.2e-16
#alternative hypothesis: true location is greater than 0

wilcox.test(y$ddg_sum[y$protein_prefix=='rps'], mu = 0, alternative = "greater")

#	Wilcoxon signed rank test with continuity correction

#data:  y$ddg_sum[y$protein_prefix == "rps"]
#V = 963333, p-value = 4.334e-05
#alternative hypothesis: true location is greater than 0

#plot
pdf('sum_effect_rplrpls.pdf',height = 4, width = 5)
ggplot(y, aes(x = ddg_sum, fill = protein_prefix)) +
    geom_histogram(position = "identity", alpha = 0.5, bins = 100) +
    geom_vline(xintercept = 0.534, linetype = "dashed", color = "blue", linewidth = 0.5) +
    geom_vline(xintercept = 1.327, linetype = "dashed", color = "red", linewidth = 0.5) +
    coord_cartesian(xlim = c(-20, 20)) +
    theme_classic() +
    labs(x = "ddG", y = "Count")
dev.off()

#2. look at effects of individual mutations M->I/L/V vs R->K
yy=read.csv('/Users/limingcai/Downloads/2025_Cymbarieae_RNA_editing/Palash_elaspic_result/elaspic_resultsv1_outgroup_to_ingroup_filtered_struct_annotated.csv')
yy$protein_prefix <- gsub("\\d+$", "", yy$protein)
filtered_yy <- yy %>%filter(grepl("^R\\d+K$|^M\\d+[ILV]$", mutation))
pdf('sum_effect_MR.pdf',height = 4, width = 5)
ggplot(filtered_yy, aes(x = ddg_value, fill = outgroup_aa)) +
    geom_density(alpha = 0.5) +
    geom_vline(xintercept = 0.491, linetype = "dashed", color = "red", linewidth = 0.5) +
    geom_vline(xintercept = -0.299, linetype = "dashed", color = "blue", linewidth = 0.5) +
    theme_classic() +
    labs(x = "ddG", y = "Count")
dev.off()

#3. surface vs buried
wilcox.test(filtered_yy$ddg_value[filtered_yy$surface_or_buried=='surface'],filtered_yy$ddg_value[filtered_yy$surface_or_buried=='buried'], alternative = "two.sided")
#	Wilcoxon rank sum test with continuity correction

#data:  filtered_yy$ddg_value[filtered_yy$surface_or_buried == "surface"] and filtered_yy$ddg_value[filtered_yy$surface_or_buried == "buried"]
#W = 872847, p-value < 2.2e-16
#alternative hypothesis: true location shift is not equal to 0

pdf('sum_effect_surfaceburied.pdf',height = 4, width = 5)
ggplot(filtered_yy, aes(x = ddg_value, fill = surface_or_buried)) +
    geom_density(alpha = 0.5) +
    geom_vline(xintercept = median(filtered_yy$ddg_value[filtered_yy$surface_or_buried=='surface']), linetype = "dashed", color = "red", linewidth = 0.5) +
    geom_vline(xintercept = median(filtered_yy$ddg_value[filtered_yy$surface_or_buried=='buried']), linetype = "dashed", color = "blue", linewidth = 0.5) +
    theme_classic() +
    labs(x = "ddG", y = "Count")
dev.off()

###########################
#II. artificial mutation
###########################

x=read.csv('ELASPIC2_artifical_mut.csv')
df=as.data.frame(x)
#############
#Identify the best model
lmm_model <- lmer(
	ddg ~ mutation_type * gene * surface_or_buried +
	taxon +                     # treat taxon as fixed
	(1 | file_name),            # file name as protein identity
	data = df
)
lm_model <- lm(
	ddg ~ mutation_type * gene * surface_or_buried + taxon,
	data = df
)
AIC(lmm_model,lm_model)
########
#          df      AIC
#lmm_model 17 484.7481
#lm_model  16 471.2931
#########
lm_model_notaxon <- lm(ddg ~ mutation_type * gene * surface_or_buried, data = df)
AIC(lm_model,lm_model_notaxon)
###############
#                 df      AIC
#lm_model         16 471.2931
#lm_model_notaxon 13 467.5145
##############

lm_model_notaxon_2way <- lm(ddg ~ (mutation_type + gene + surface_or_buried)^2, data=df)
lm_model_notaxon_1way <- lm(ddg ~ (mutation_type + gene + surface_or_buried), data=df)

anova(lm_model_notaxon, lm_model_notaxon_2way)

Analysis of Variance Table

Model 1: ddg ~ mutation_type * gene * surface_or_buried
Model 2: ddg ~ (mutation_type + gene + surface_or_buried)^2
  Res.Df    RSS Df Sum of Sq      F Pr(>F)
1    156 136.20                           
2    158 139.21 -2   -3.0048 1.7207 0.1823


AIC(lm_model_notaxon, lm_model_notaxon_2way)
#                      df      AIC
#lm_model_notaxon      13 467.5145
#lm_model_notaxon_2way 11 467.1804

AIC(lm_model_notaxon_2way, lm_model_notaxon_1way)
#                      df      AIC
#lm_model_notaxon_2way 11 467.1804
#lm_model_notaxon_1way  6 460.9553

#################
#The best model is linear model no interaction
################
summary(lm_model_notaxon_1way)

Call:
lm(formula = ddg ~ (mutation_type + gene + surface_or_buried), 
    data = df)

Residuals:
     Min       1Q   Median       3Q      Max 
-2.50008 -0.63768  0.00341  0.61568  2.30648 

Coefficients:
                         Estimate Std. Error t value Pr(>|t|)    
(Intercept)               0.83815    0.19867   4.219 4.07e-05 ***
mutation_typeR           -0.48851    0.17549  -2.784  0.00601 ** 
generps                  -0.37003    0.15342  -2.412  0.01698 *  
surface_or_buriedburied  -0.17199    0.17354  -0.991  0.32313    
surface_or_buriedsurface  0.05088    0.19196   0.265  0.79131    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.9313 on 163 degrees of freedom
Multiple R-squared:  0.08942,	Adjusted R-squared:  0.06708 
F-statistic: 4.002 on 4 and 163 DF,  p-value: 0.004007

#plotting
pdf('artificial_mutation_type.pdf',height = 4, width = 5)
ggplot(df, aes(x = ddg, fill = mutation_type)) +
	geom_histogram(position = "identity", alpha = 0.5, bins = 20) +
	geom_vline(xintercept = 0.542, linetype = "dashed", color = "blue", linewidth = 0.5) +
    geom_vline(xintercept = 0.150, linetype = "dashed", color = "red", linewidth = 0.5) +
	theme_classic() +
	labs(x = "ddG", y = "Count")
dev.off()

