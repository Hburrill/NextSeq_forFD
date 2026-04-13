####### Load packages #######
tools::package_dependencies("Matrix", which = "LinkingTo", reverse = TRUE)[[1L]]
install.packages("emmeans", type = "source")
install.packages("lme4", type = "source")
install.packages("Matrix", type = "source")

library(lmerTest)
library(Matrix)
library(lme4)
library(emmeans)
library(readxl)
library(tidyverse) #for all data wrangling
library(cowplot) #for manuscript ready figures
library(ggplot2)
library(ggpmisc)
library(ggpubr)
library(ggsignif)
library(writexl)
library(interactions)
# note
library(sensemakr)
library(MuMIn)

# 2021 ----
setwd("C:/Users/haley/OneDrive - University of Kansas/DI")
DI <- read.csv("DiseaseIncidence2021cc.csv")
head(DI)
DI <- na.omit(DI)

# full model
yr1 <- lmer(DI_1 ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI)
anova(yr1, type='3')

DI$SpRich <- as.factor(DI$SpRich) # change to factor for figure only
sprich1 <- lmer(DI_1 ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI)
yr1sprich <- as.data.frame(emmeans(sprich1, specs=~Species:SpRich, pbkrtest.limit = 6367))
yr1sprich
DI$SpRich <- as.numeric(DI$SpRich) # change back to numeric
sprichfig1 <- emmeans(sprich1, specs=~Species:SpRich, pbkrtest.limit = 6367) %>% as.data.frame() %>% ggplot(.,aes(x=SpRich,y=emmean))+ geom_point(aes(color="purple"))+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_smooth(data = DI, color= "purple", method="lm", se=F, aes(x=SpRich, y=DI_1)) + theme(legend.position="none") + xlab("Plant species richness") + ylab("Mean disease incidence by species") + ggtitle("Dilution with plant species richness 2021")
sprichfig1

# phylofam fig
phylo1 <- emmeans(yr1, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame()
phylo1
phylofig3 <- ggplot(phylo1,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+ geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")
ggsave(phylofig3, filename="phylofamfig-byfam2.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

# make fig for precip, what's the trend here?
precip1 <- emmeans(yr1, specs=~Species:Precip, pbkrtest.limit = 6367) %>% as.data.frame()
precipfig <- ggplot(precip1,aes(x=factor(Precip, level=c('50%','150%')),color=Precip,y=emmean))+
  geom_point() + scale_color_manual(values=c('skyblue','red'))+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) +
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  labs(title="Disease Incidence Response to Precip by Species", x="Precipiation Treatment", y = "Mean Disease Incidence") + theme(legend.position="none")
ggsave(precipfig, filename="precip-byfam.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

phylofig3 <- emmeans(full_model2, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame() %>%
  ggplot(.,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+
  geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3)+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")
ggsave(phylofig3, filename="phylofamfig-byfam2.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)


# Plot linear mixed-effects model
#plot(residuals(yr1)~fitted(yr1)) # square-root transformation improves heteroscedasticity

### Aster ----
# silint
DI_SILINT1 <- DI[which(DI$Species=='SILINT'),]
# model with plot as random effect
model_sil1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SILINT1)
anova(model_sil1, type='3') # dropping highest order interaction
write_xlsx(as.data.frame(anova(model_sil1, type='3')), "SIL1_out.xlsx")

# CORTIN
DI_COR1 <- DI[which(DI$Species=='CORTIN'),]
# RUN mixed effects model
model_COR1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_COR1)
anova(model_COR1, type='3')
write_xlsx(as.data.frame(anova(model_COR1, type='3')), "COR1_out.xlsx")

# LIAPYC
DI_LIA1 <- DI[which(DI$Species=='LIAPYC'),]
# RUN mixed effects model
model_LIA1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_LIA1)
anova(model_LIA1, type='3')
write_xlsx(as.data.frame(anova(model_LIA1, type='3')), "LIA1_out.xlsx")

# HELMOL
DI_HEL1 <- DI[which(DI$Species=='HELMOL'),]
# RUN mixed effects model
model_HEL1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_HEL1)
anova(model_HEL1, type='3')
write_xlsx(as.data.frame(anova(model_HEL1, type='3')), "HEL1_out.xlsx")

# EUPALT
DI_EUP1 <- DI[which(DI$Species=='EUPALT'),]
# RUN mixed effects model
model_EUP1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_EUP1)
anova(model_EUP1, type='3') # SpRich, phylofam, precip, plnsprich*phylo, SpRich*precip
write_xlsx(as.data.frame(anova(model_EUP1, type='3')), "EUP1_out.xlsx")

# ECHPAL
DI_ECH1 <- DI[which(DI$Species=='ECHPAL'),]
# RUN mixed effects model
model_ECH1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ECH1)
anova(model_ECH1, type='3')
write_xlsx(as.data.frame(anova(model_ECH1, type='3')), "ECH1_out.xlsx")

### Fab ----
# DALPUR
DI_DALP1 <- DI[which(DI$Species=='DALPUR'),]
# RUN mixed effects model
model_DALP1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALP1)
anova(model_DALP1, type='3')
write_xlsx(as.data.frame(anova(model_DALP1, type='3')), "DALP1_out.xlsx")

# DALCAN
DI_DALC1 <- DI[which(DI$Species=='DALCAN'),]
# RUN mixed effects model
model_DALC1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALC1)
anova(model_DALC1, type='3') # sprich
write_xlsx(as.data.frame(anova(model_DALC1, type='3')), "DALC1_out.xlsx")

# CHAFAS
DI_CHA1 <- DI[which(DI$Species=='CHAFAS'),]
# RUN mixed effects model
model_CHA1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_CHA1)
anova(model_CHA1, type='3')
write_xlsx(as.data.frame(anova(model_CHA1, type='3')), "CHA1_out.xlsx")

# DESCAN
DI_DESC1 <- DI[which(DI$Species=='DESCAN'),]
# RUN mixed effects model
model_desc1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESC1)
anova(model_desc1, type='3')
write_xlsx(as.data.frame(anova(model_desc1, type='3')), "DESC1_out.xlsx")

# AMOCAN
DI_AMO1 <- DI[which(DI$Species=='AMOCAN'),]
# RUN mixed effects model
model_AMO1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AMO1)
anova(model_AMO1, type='3')
write_xlsx(as.data.frame(anova(model_AMO1, type='3')), "AMO1_out.xlsx")

# DESILL
DI_DESI1 <- DI[which(DI$Species=='DESILL'),]
# RUN mixed effects model
model_desi1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESI1)
anova(model_desi1, type='3')
write_xlsx(as.data.frame(anova(model_desi1, type='3')), "DESI1_out.xlsx")

### Poa ----
# ELYCAN
DI_ELY1 <- DI[which(DI$Species=='ELYCAN'),]
# RUN mixed effects model
model_ely1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ELY1)
anova(model_ely1, type='3')
write_xlsx(as.data.frame(anova(model_ely1, type='3')), "ELY1_out.xlsx")

# ANDGER
DI_AND1 <- DI[which(DI$Species=='ANDGER'),]
# RUN mixed effects model
model_and1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AND1)
anova(model_and1, type='3')
write_xlsx(as.data.frame(anova(model_and1, type='3')), "AND1_out.xlsx")

# SCHSCO
DI_SCH1 <- DI[which(DI$Species=='SCHSCO'),]
# RUN mixed effects model
model_sch1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SCH1)
anova(model_sch1, type='3') # precip by phylofam
write_xlsx(as.data.frame(anova(model_sch1, type='3')), "SCH1_out.xlsx")

# PANVIR
DI_PAN1 <- DI[which(DI$Species=='PANVIR'),]
# RUN mixed effects model
model_pan1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_PAN1)
anova(model_pan1, type='3')
write_xlsx(as.data.frame(anova(model_pan1, type='3')), "PAN1_out.xlsx")

# KOEMAC
DI_KO1 <- DI[which(DI$Species=='KOEMAC'),]
# RUN mixed effects model
model_ko1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_KO1)
anova(model_ko1, type='3')
write_xlsx(as.data.frame(anova(model_ko1, type='3')), "ko1_out.xlsx")

# BOUGRA
DI_BO1 <- DI[which(DI$Species=='BOUGRA'),]
# RUN mixed effects model
model_bo1 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_BO1)
anova(model_bo1, type='3')
write_xlsx(as.data.frame(anova(model_bo1, type='3')), "BO1_out.xlsx")

# 2022 ----
setwd("C:/Users/haley/OneDrive - University of Kansas/DI")
DI_2 <- read.csv("DiseaseIncidence2022cc.csv")
head(DI_2)
DI_2 <- na.omit(DI_2)

# full model
yr2 <- lmer(DI_1 ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_2)
anova(yr2, type='3') # type 2 thinks of it more separate, while type 3

DI_2$SpRich <- as.factor(DI_2$SpRich)
sprich2 <- lmer(DI_1 ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_2)
anova(sprich2, type='3')
yr2sprich <- as.data.frame(emmeans(sprich2, specs=~Species:SpRich, pbkrtest.limit = 6367))
yr2sprich
DI_2$SpRich <- as.numeric(DI_2$SpRich)


phylofig3 <- emmeans(full_model2, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame() %>%
  ggplot(.,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+
  geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3)+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")
ggsave(phylofig3, filename="phylofamfig-byfam2.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)


# just fung
DI_fung <- DI_2[(DI_2$Path_type=='F'),]
DI_fung$SpRich <- as.numeric(DI_fung$SpRich)
fungmod <- lmer(DI ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_fung)
anova(fungmod, type='3')

### Aster ----
# SILINT
DI_SIL2 <- DI_2[which(DI_2$Species=='SILINT'),]
# model with plot as random effect
model_sil2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SIL2)
anova(model_sil2, type='3') # dropping highest order interaction
write_xlsx(as.data.frame(anova(model_sil2, type='3')), "SIL2_out.xlsx")

# LIAPYC
DI_LIA2 <- DI_2[which(DI_2$Species=='LIAPYC'),]
# RUN mixed effects model
model_LIA2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_LIA2)
anova(model_LIA2, type='3')
write_xlsx(as.data.frame(anova(model_LIA2, type='3')), "LIA2_out.xlsx")

# EUPALT
DI_EUP2 <- DI_2[which(DI_2$Species=='EUPALT'),]
# RUN mixed effects model
model_EUP2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_EUP2)
anova(model_EUP2, type='3') # SpRich, phylofam, precip, plnsprich*phylo, SpRich*precip
write_xlsx(as.data.frame(anova(model_EUP2, type='3')), "EUP2_out.xlsx")

# ECHPAL
DI_ECH2 <- DI_2[which(DI_2$Species=='ECHPAL'),]
# RUN mixed effects model
model_ECH2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ECH2)
anova(model_ECH2, type='3')
write_xlsx(as.data.frame(anova(model_ECH2, type='3')), "ECH2_out.xlsx")

# CORTIN
DI_COR2 <- DI_2[which(DI_2$Species=='CORTIN'),]
# RUN mixed effects model
model_COR2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_COR2)
anova(model_COR2, type='3')
write_xlsx(as.data.frame(anova(model_COR2, type='3')), "COR2_out.xlsx")

# HELMOL
DI_HEL2 <- DI_2[which(DI_2$Species=='HELMOL'),]
# RUN mixed effects model
model_HEL2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_HEL2)
anova(model_HEL2, type='3')
write_xlsx(as.data.frame(anova(model_HEL2, type='3')), "HEL2_out.xlsx")

### Fab ----
# DALPUR
DI_DALP2 <- DI_2[which(DI_2$Species=='DALPUR'),]
# RUN mixed effects model
model_DALP2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALP2)
anova(model_DALP2, type='3')
write_xlsx(as.data.frame(anova(model_DALP2, type='3')), "DALP2_out.xlsx")

# DALCAN
DI_DALC2 <- DI_2[which(DI_2$Species=='DALCAN'),]
# RUN mixed effects model
model_DALC2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALC2)
anova(model_DALC2, type='3') # plot 3 way interaction, 4 lines
write_xlsx(as.data.frame(anova(model_DALC2, type='3')), "DALC2_out.xlsx")

# DESCAN
DI_DESC2 <- DI_2[which(DI_2$Species=='DESCAN'),]
# RUN mixed effects model
model_desc2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESC2)
anova(model_desc2, type='3')
write_xlsx(as.data.frame(anova(model_desc2, type='3')), "DESC2_out.xlsx")

# AMOCAN
DI_AMO2 <- DI_2[which(DI_2$Species=='AMOCAN'),]
# RUN mixed effects model
model_AMO2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AMO2)
anova(model_AMO2, type='3')
write_xlsx(as.data.frame(anova(model_AMO2, type='3')), "AMO2_out.xlsx")

# DESILL
DI_DESI2 <- DI_2[which(DI_2$Species=='DESILL'),]
# RUN mixed effects model
model_desi2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESI2)
anova(model_desi2, type='3')
write_xlsx(as.data.frame(anova(model_desi2, type='3')), "DESI2_out.xlsx")

# CHAFAS
DI_CHA2 <- DI_2[which(DI_2$Species=='CHAFAS'),]
# RUN mixed effects model
model_CHA2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_CHA2)
anova(model_CHA2, type='3')
write_xlsx(as.data.frame(anova(model_CHA2, type='3')), "CHA2_out.xlsx")

### Poa ----
# SCHSCO
DI_SCH2 <- DI_2[which(DI_2$Species=='SCHSCO'),]
# RUN mixed effects model
model_sch2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SCH2)
anova(model_sch2, type='3') # precip
write_xlsx(as.data.frame(anova(model_sch2, type='3')), "SCH2_out.xlsx")

# PANVIR
DI_PAN2 <- DI_2[which(DI_2$Species=='PANVIR'),]
# RUN mixed effects model
model_pan2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_PAN2)
anova(model_pan, type='3')
write_xlsx(as.data.frame(anova(model_pan2, type='3')), "PAN2_out.xlsx")

# BOUGRA
DI_BO2 <- DI_2[which(DI_2$Species=='BOUGRA'),]
# RUN mixed effects model
model_bo2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_BO2)
anova(model_bo2, type='3')
write_xlsx(as.data.frame(anova(model_bo2, type='3')), "BO2_out.xlsx")

# ELYCAN
DI_ELY2 <- DI_2[which(DI_2$Species=='ELYCAN'),]
# RUN mixed effects model
model_ely2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ELY2)
anova(model_ely2, type='3')
write_xlsx(as.data.frame(anova(model_ely2, type='3')), "ELY2_out.xlsx")

# ANDGER
DI_AND2 <- DI_2[which(DI_2$Species=='ANDGER'),]
# RUN mixed effects model
model_and2 <- lmer(DI_1 ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AND2)
anova(model_and2, type='3')
write_xlsx(as.data.frame(anova(model_and2, type='3')), "AND2_out.xlsx")

# 2021 & 2022 ----
setwd("C:/Users/haley/OneDrive - University of Kansas/DI")
DI_12 <- read.csv("DiseaseIncidence2021-2022cc.csv")
head(DI_12)
DI_12 <- na.omit(DI_12)

my_model <- lm(DI_1 ~ SpRich, DI_12)
summary(my_model)
ols_plot_resid_fit(my_model)

# run full model for both years
bothyrs <- lmer(DI_1 ~ Subblock + Year + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_12)
anova(bothyrs, type='3')

# species as random effect
maybe <- lmer(DI_1 ~ Subblock + Year + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + (1|Species:SpRich) + (1|Plot) + (1|Subblock:Precip) + (1|Species) + (1|Species:Phylo) + (1|Species:Precip), data=DI_12)
anova(maybe, type='3')
summary(maybe, type='3')

DI_12$SpRich <- as.factor(DI_12$SpRich) # change to factor for figure only
full_sprichfact <- lmer(DI_1 ~ Subblock + Year + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_12)
full_sprich <- emmeans(full_sprichfact, specs=~Species:SpRich, pbkrtest.limit = 6367) %>% as.data.frame()
DI_12$SpRich <- as.numeric(DI_12$SpRich) # change back

sprichfig <- emmeans(full_sprichfact, specs=~Species:SpRich, pbkrtest.limit = 6367) %>% as.data.frame() %>% ggplot(.,aes(x=SpRich,y=emmean))+
  geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_smooth(data = DI_12, color= "black", method="lm", se=F, aes(x=SpRich, y=DI_1)) + theme(legend.position="none") + xlab("Plant species richness") + ylab("Mean disease incidence by species") + ggtitle("Dilution with plant species richness")
ggsave(sprichfig, filename="sprichfig.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)
# change back to numeric
DI_12$SpRich <- as.numeric(DI_12$SpRich)

# phylofam fig
phylo12 <- emmeans(full_model2, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame()
phylofig3 <- ggplot(phylo12,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+ geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3)+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")
ggsave(phylofig3, filename="phylofamfig-byfam2.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

# make fig for precip, what's the trend here?
precipfig <- emmeans(full_model2, specs=~Species:Precip, pbkrtest.limit = 6367) %>% as.data.frame() %>%
  ggplot(.,aes(x=factor(Precip, level=c('50%','150%')),color=Precip,y=emmean))+
  geom_point() + scale_color_manual(values=c('skyblue','red'))+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) +
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  labs(title="Disease Incidence Response to Precip by Species", x="Precipiation Treatment", y = "Mean Disease Incidence") + theme(legend.position="none")
ggsave(precipfig, filename="precip-byfam.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

phylofig3 <- emmeans(full_model2, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame() %>%
  ggplot(.,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+
  geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3)+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")
ggsave(phylofig3, filename="phylofamfig-byfam2.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

## final figs 2021-2022 ----
# add to fig for 2021
sprichfig12 <-  ggplot(yr1sprich, aes(x=SpRich,y=emmean)) + geom_point(color="purple")+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_smooth(data = DI, color= "purple", method="lm", se=F, aes(x=SpRich, y=DI_1)) + theme(legend.position="none") + xlab("Plant species richness") + ylab("Mean disease incidence by species") + ggtitle("Dilution with plant species richness across 2021 & 2022") + geom_smooth(data = DI_2, color= "darkslategrey", method="lm", se=F, aes(x=SpRich, y=DI_1)) + geom_point(data=yr2sprich, color="darkslategrey", aes(x=SpRich,y=emmean)) 
#geom_smooth(data = DI_12, color= "purple", method="lm", se=F, aes(x=SpRich, y=DI_1))
sprichfig12
ggsave(sprichfig12, filename="sprichfig12.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

# phylofam fig
phylo2 <- emmeans(yr2, specs=~Phylo:Species, pbkrtest.limit = 6367) %>% as.data.frame()
phylo2
phylofig3 <- ggplot(phylo2,aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')),y=emmean))+ geom_point()+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(legend.position="none") + labs(title="Mean Disease Incidence Between Phylo Dispersion", x="Phylogenetic Dispersion", y = "Mean Disease Incidence")

#phylofig12
#ggsave(phylofig12, filename="phylofig12.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

write_xlsx(as.data.frame(phylo1), "phylo1.xlsx")
write_xlsx(as.data.frame(phylo2), "phylo2.xlsx")
write_xlsx(as.data.frame(phylo12), "phylo12.xlsx")
phylo123 <- read.csv("phylo123.csv")
head(phylo123)
phylo123$Year
phylo123_no3 <- phylo123[(phylo123$Year=='2021') | (phylo123$Year=='2022'),]
# combine into 1 dataset and try again?
phylofig12 <- ggplot(phylo123_no3, aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')), color=Year, y=emmean)) + geom_point(size=3, aes(color=Year), position=bleh) + scale_color_manual(values=c("purple","darkslategrey")) + facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL, color=Year), width=0.5, size=1, position=bleh) + labs(title="Dilution with plant family richness across 2021 & 2022", x="Plant family richness", y = "Mean disease incidence by species")
phylofig12
ggsave(phylofig12, filename="phylofig12.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

# make fig for precip, what's the trend here?
precip2 <- emmeans(yr2, specs=~Species:Precip, pbkrtest.limit = 6367) %>% as.data.frame()
precipfig <- ggplot(.,aes(x=factor(Precip, level=c('50%','150%')),color=Precip,y=emmean))+
  geom_point() + scale_color_manual(values=c('skyblue','red'))+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) +
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  labs(title="Disease Incidence Response to Precip by Species", x="Precipiation Treatment", y = "Mean Disease Incidence") + theme(legend.position="none")
ggsave(precipfig, filename="precip-byfam.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)


#### Aster ####
DI_12$SpRich <- as.numeric(DI_12$SpRich)
# SILINT
SILINT12 <- DI_12[which(DI_12$Species=='SILINT'),]
# model with plot as random effect
model_sil12 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=SILINT12)
anova(model_sil12, type='3') # SpRich, phylofam, path sp
SIL12_out <- as.data.frame(anova(model_sil12, type='3'))
write_xlsx(SIL12_out, "SIL12_out.xlsx")

SILover <- SILINT2022[(SILINT2022$Phylo=='Multi_fam') | (SILINT2022$SpRich==1),]
# overdisp w mono
model_silover <- glm(DI_1 ~ Subblock + SpRich, data=SILover)
summary(model_silover, type='2')

SILund <- SILINT2022[(SILINT2022$Phylo=='Under'),] # underdisp
model_silund <- glm(DI_1 ~ Subblock + SpRich, data=SILund)
summary(model_silund, type='2') 

ggplot(SILover, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  +
  labs(title="Silphium disease response to\nplant species richness", x="Log transformed Plant Species Richness", y = "Disease Incidence") + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# for meta
SIL50 <- SILINT2022[(SILINT2022$Precip=='50%'),]
mm_sil50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=SIL50)
summary(mm_sil50)
emmeans(mm_sil50, specs=~PhyloFam:SpRich) %>% as.data.frame()

SIL150 <- SILINT2022[(SILINT2022$Precip=='150%'),]
mm_sil150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=SIL150)
summary(mm_sil150)
emmeans(mm_sil150, specs=~PhyloFam:SpRich) %>% as.data.frame()

silund <- SILINT2022[(SILINT2022$PhyloFam=='Aster'),] # n 320
silov <- SILINT2022[(SILINT2022$PhyloFam=='Multi_fam'),] # n 224

# LIAPYC
liapyc2022 <- DI_12[which(DI_12$Species=='LIAPYC'),]
# RUN mixed effects model
model_LIA <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=liapyc2022)
anova(model_LIA, type='3') # SpRich, SpRich*precip
LIA_out <- as.data.frame(anova(model_LIA, type='3'))
write_xlsx(LIA_out, "LIA_out.xlsx")

ggplot(liapyc2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  +
  labs(title="Liapyc disease response to\nplant species richness", x="Log transformed Plant Species Richness", y = "Disease Incidence") + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# plnt sp rich
ggplot(liapyc2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="black") + 
  labs(title="Liatris disease response to\nplant species richness", x="Log transformed Plant Species Richness", y = "Disease Incidence") +
  scale_linetype_manual()
#ggsave(lia1, filename="lia_SpRich.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

lia_int <- ggplot(liapyc2022, aes(x=SpRich, y=DI_1, fill=Precip)) +   geom_smooth(method=lm, col="black") +   labs(title="Liatris Disease Incidence response\nto Precipitation", x="Plant Species Richness", y = "Disease Incidence")
ggsave(lia_int, filename="lia_interaction.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

emmeans(model2_LIA, specs=~PhyloFam:Year) %>% as.data.frame() %>%
  ggplot(.,aes(x=PhyloFam,color=Year,y=emmean))+
  geom_point()+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

# for meta
LIA50 <- liapyc2022[(liapyc2022$Precip=='50%'),]
mm_LIA50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=LIA50)
summary(mm_LIA50)
emmeans(mm_LIA50, specs=~PhyloFam:SpRich) %>% as.data.frame()

LIA150 <- liapyc2022[(liapyc2022$Precip=='150%'),]
mm_LIA150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=LIA150)
summary(mm_LIA150)
emmeans(mm_LIA150, specs=~PhyloFam:SpRich) %>% as.data.frame()

liaund <- liapyc2022[(liapyc2022$PhyloFam=='Aster'),] # n 143
liaov <- liapyc2022[(liapyc2022$PhyloFam=='Multi_fam'),] # n 112

# EUPALT
eup2022 <- DI_12[which(DI_12$Species=='EUPALT'),]
# RUN mixed effects model
model_EUP <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:Precip + SpRich:PhyloFam + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=eup2022)
anova(model_EUP, type='3') # SpRich, phylofam, precip, plnsprich*phylo, SpRich*precip
EUP_out <- as.data.frame(anova(model_EUP, type='3'))
write_xlsx(EUP_out, "EUP_out.xlsx")

eup50 <- eup2022[(eup2022$Precip=='A'),]
EUP50over <- eup50[(eup50$Phylo=='Over') | (eup50$SpRich==1),] # overdisp, mono, 50precip
model_EUP50over <- glm(DI_1 ~ Subblock + SpRich, data=EUP50over)
summary(model_EUP50over, type='2')

EUP50und <- eup50[(eup50$Phylo=='Under'),] # underdisp, 50precip
model_EUP50und <- glm(DI_1 ~ Subblock + SpRich, data=EUP50und)
summary(model_EUP50und, type='2')


eup150 <- eup2022[(eup2022$Precip=='B'),]
EUP150over <- eup150[(eup150$Phylo=='Over') | (eup150$SpRich==1),] # overdisp, mono, 150precip
model_EUP150over <- glm(DI_1 ~ Subblock + SpRich, data=EUP150over)
summary(model_EUP150over, type='2')

EUP150und <- eup150[(eup150$Phylo=='Under'),] # underdisp, 150precip
model_EUP150und <- glm(DI_1 ~ Subblock + SpRich, data=EUP150und)
summary(model_EUP150und, type='2')

ggplot(eup2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# for meta
EUP50 <- eup2022[(eup2022$Precip=='50%'),]
mm_EUP50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=EUP50)
summary(mm_EUP50)
emmeans(mm_EUP50, specs=~PhyloFam:SpRich) %>% as.data.frame()

EUP150 <- eup2022[(eup2022$Precip=='150%'),]
mm_EUP150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=EUP150)
summary(mm_EUP150)
emmeans(mm_EUP150, specs=~PhyloFam:SpRich) %>% as.data.frame()

# plntdiv
ggplot(eup2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="orange")+ labs(title="Eupatorium disease in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "EUPALT Disease Incidence")+ scale_linetype_manual()
#ggsave(eup1, filename="eupalt_SpRich.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

eup_int <- ggplot(eup2022, aes(x=log(SpRich), y=DI_1, fill=Precip)) +   geom_smooth(method=lm, col="black") +   labs(title="Eupalt Disease Incidence response to Precipitation", x="Plant Species Richness", y = "Disease Incidence")
ggsave(eup_int, filename="eupalt_interaction.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# phylofam
ggplot(eup2022, aes(x=PhyloFam, y=DI_1, color=PhyloFam)) +
  geom_boxplot(fill=NA) +
  labs(title="EUPALT DI in response to Phylogenetic Dispersion", x="Phylogenetic Dispersion", y = "EUPALT Disease Incidence") + theme(legend.position="none")
# aster(under) higher DI than overdisp

# precip
ggplot(eup2022, aes(x=Precip, y=DI_1, color=Precip)) +
  geom_boxplot(fill=NA) +
  labs(title="EUPALT DI in response to Precip", x="Precip", y = "EUPALT Disease Incidence")
#ggsave(aup_precip, filename="eupalt_precip.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

eupund <- eup2022[(eup2022$PhyloFam=='Aster'),] # n 222
eupov <- eup2022[(eup2022$PhyloFam=='Multi_fam'),] # n 168

# ns
# CORTIN
cor2022 <- DI_12[which(DI_12$Species=='CORTIN'),]
# RUN mixed effects model
model_COR <- lmer(DI_1 ~ Subblock + Year + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + (1|Plot) + (1|Subblock:Precip), data=cor2022)
anova(model_COR, type='3')
COR_out <- as.data.frame(anova(model_COR, type='3'))
write_xlsx(COR_out, "COR_out.xlsx")

sprich_cor <- lm(DI_1 ~ Subblock + SpRich, data=cor2022)
summary(sprich_cor)

# for meta
COR50 <- cor2022[(cor2022$Precip=='50%'),]
mm_COR50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=COR50)
summary(mm_COR50)
emmeans(mm_COR50, specs=~PhyloFam:SpRich) %>% as.data.frame()

COR150 <- cor2022[(cor2022$Precip=='150%'),]
mm_COR150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=COR150)
summary(mm_COR150)
emmeans(mm_COR150, specs=~PhyloFam:SpRich) %>% as.data.frame()

corund <- cor2022[(cor2022$PhyloFam=='Aster'),] # n 119
corov <- cor2022[(cor2022$PhyloFam=='Multi_fam'),] # n 112

# ECHPAL
ech2022 <- DI_12[which(DI_12$Species=='ECHPAL'),]
# RUN mixed effects model
model_ECH <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:Precip + SpRich:PhyloFam + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=ech2022)
anova(model_ECH, type='3') # na
ECH_out <- as.data.frame(anova(model_ECH, type='3'))
write_xlsx(ECH_out, "ECH_out.xlsx")

sprich_ech <- glm(DI_1 ~ Subblock + SpRich, data=ech2022)
summary(sprich_ech, type='2')

# for meta
ECH50 <- ech2022[(ech2022$Precip=='50%'),]
mm_ECH50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=ECH50)
summary(mm_ECH50)
emmeans(mm_ECH50, specs=~PhyloFam:SpRich) %>% as.data.frame()

ECH150 <- ech2022[(ech2022$Precip=='150%'),]
mm_ECH150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=ECH150)
summary(mm_ECH150)
emmeans(mm_ECH150, specs=~PhyloFam:SpRich) %>% as.data.frame()

echund <- ech2022[(ech2022$PhyloFam=='Aster'),] # n 195
echov <- ech2022[(ech2022$PhyloFam=='Multi_fam'),] # n 169

# HELMOL
hel2022 <- DI_12[which(DI_12$Species=='HELMOL'),]
# RUN mixed effects model
model_HEL <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=hel2022)
anova(model_HEL, type='3')
HEL_out <- as.data.frame(anova(model_HEL, type='3'))
write_xlsx(HEL_out, "HEL_out.xlsx")

sprich_hel <- lm(DI_1 ~ Subblock + SpRich, data=hel2022)
summary(sprich_hel)

# for meta
HEL50 <- hel2022[(hel2022$Precip=='50%'),]
mm_HEL50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=HEL50)
summary(mm_HEL50)
emmeans(mm_HEL50, specs=~PhyloFam:SpRich) %>% as.data.frame()

HEL150 <- hel2022[(hel2022$Precip=='150%'),]
mm_HEL150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=HEL150)
summary(mm_HEL150)
emmeans(mm_HEL150, specs=~PhyloFam:SpRich) %>% as.data.frame()

helund <- hel2022[(hel2022$PhyloFam=='Aster'),] # n 239
helov <- hel2022[(hel2022$PhyloFam=='Multi_fam'),] # n 192

#### Fab ####
# CHAFAS
cha2022 <- DI_12[which(DI_12$Species=='CHAFAS'),]
# RUN mixed effects model
model_CHA <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=cha2022)
anova(model_CHA, type='3') # na
CHA_out <- as.data.frame(anova(model_CHA, type='3'))
write_xlsx(CHA_out, "CHA_out.xlsx")

sprich_cha <- glm(DI_1 ~ Subblock + SpRich, data=cha2022)
summary(sprich_cha, type='2')

ggplot(cha2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(cha2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="orange")+ labs(title="CHAFAS disease in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "Disease Incidence")+ scale_linetype_manual()+
  stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# for meta
CHA50 <- cha2022[(cha2022$Precip=='50%'),]
mm_CHA50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=CHA50)
summary(mm_CHA50)
emmeans(mm_CHA50, specs=~PhyloFam:SpRich) %>% as.data.frame()

CHA150 <- cha2022[(cha2022$Precip=='150%'),]
mm_CHA150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=CHA150)
summary(mm_CHA150)
emmeans(mm_CHA150, specs=~PhyloFam:SpRich) %>% as.data.frame()

chaund <- cha2022[(cha2022$PhyloFam=='Fab'),] # n 190
chapov <- cha2022[(cha2022$PhyloFam=='Multi_fam'),] # n 181

# DALPUR
dalp2022 <- DI_12[which(DI_12$Species=='DALPUR'),]
#dalp2022$Year <- as.factor(dalp2022$Year)
# RUN mixed effects model
model_DALP <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=dalp2022)
anova(model_DALP, type='3') # phylofam
DALP_out <- as.data.frame(anova(model_DALP, type='3'))
write_xlsx(DALP_out, "DALP_out.xlsx")

dalpover <- dalp2022[(dalp2022$Phylo=='Over') | (dalp2022$SpRich==1),]
model_DALPover <- glm(DI_1 ~ Subblock + SpRich, data=dalpover)
summary(model_DALPover, type='2')

dalpund <- dalp2022[(dalp2022$Phylo=='Under'),]
model_DALPund <- glm(DI_1 ~ Subblock + SpRich, data=dalpund)
summary(model_DALPund, type='2')

ggplot(dalp2022, aes(x=log(SpRich),y=DI_1, color=Phylo))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

emmeans(model2_DALP, specs=~PhyloFam:Year) %>% as.data.frame() %>%
  ggplot(.,aes(x=PhyloFam,color=Year,y=emmean))+
  geom_point()+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

#ggsave(dalp1, filename="dalp_phylo.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

ggplot(dalp2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="orange")+ labs(title="Dalpur disease in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "DALPUR Disease Incidence")+ scale_linetype_manual()+
  stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# for meta
DALP50 <- dalp2022[(dalp2022$Precip=='50%'),]
mm_DALP50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DALP50)
summary(mm_DALP50)
emmeans(mm_DALP50, specs=~PhyloFam:SpRich) %>% as.data.frame()

DALP150 <- dalp2022[(dalp2022$Precip=='150%'),]
mm_DALP150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DALP150)
summary(mm_DALP150)
emmeans(mm_DALP150, specs=~PhyloFam:SpRich) %>% as.data.frame()

dalpund <- dalp2022[(dalp2022$PhyloFam=='Fab'),] # n 161
dalpov <- dalp2022[(dalp2022$PhyloFam=='Multi_fam'),] # n 162

# DALCAN
dalc2022 <- DI_12[which(DI_12$Species=='DALCAN'),]
# RUN mixed effects model
model_DALC <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=dalc2022)
anova(model_DALC, type='3') # SpRich, phylofam, phylo*precip
DALC_out <- as.data.frame(anova(model_DALC, type='3'))
write_xlsx(DALC_out, "DALC_out.xlsx")

dalcover <- dalc2022[(dalc2022$Phylo=='Over') | (dalc2022$SpRich==1),]
model_DALCover <- glm(DI_1 ~ Subblock + SpRich, data=dalcover)
summary(model_DALCover, type='2')

dalcund <- dalc2022[(dalc2022$Phylo=='Under'),]
model_DALCund <- glm(DI_1 ~ Subblock + SpRich, data=dalcund)
summary(model_DALCund, type='2')

ggplot(dalc2022, aes(x=log(SpRich),y=DI_1, color=PhyloFam))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(dalc2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="black")+
  labs(title="Dalia can. DI in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "Disease Incidence") +
  scale_linetype_manual()
#ggsave(dalc1, filename="dalcan_SpRich.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

emmeans(model2_DALC, specs=~PhyloFam:Year) %>% as.data.frame() %>%
  ggplot(.,aes(x=PhyloFam,color=Year,y=emmean))+
  geom_point()+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

emmeans(model2_DALC, specs=~PhyloFam:Precip) %>% as.data.frame() %>%
  ggplot(.,aes(x=PhyloFam,color=Precip,y=emmean))+
  geom_point()+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))+
  labs(title="Dalcan disease response to phylogenetic\n dispersion and precipitation", x="Phylogenetic Dispersion", y = "Mean disease incidence") 

# for meta
DALC50 <- dalc2022[(dalc2022$Precip=='50%'),]
mm_DALC50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DALC50)
summary(mm_DALC50)
emmeans(mm_DALC50, specs=~PhyloFam:SpRich) %>% as.data.frame()

DALC150 <- dalc2022[(dalc2022$Precip=='150%'),]
mm_DALC150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DALC150)
summary(mm_DALC150)
emmeans(mm_DALC150, specs=~PhyloFam:SpRich) %>% as.data.frame()

dalcund <- dalc2022[(dalc2022$PhyloFam=='Fab'),] # n 160
dalcov <- dalc2022[(dalc2022$PhyloFam=='Multi_fam'),] # n 203

# DESCAN
desc2022 <- DI_12[which(DI_12$Species=='DESCAN'),]
# RUN mixed effects model
model_desc <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=desc2022)
anova(model_desc, type='3') # SpRich, SpRich*phylofam
DESC_out <- as.data.frame(anova(model_desc, type='3'))
write_xlsx(DESC_out, "DESC_out.xlsx")

descover <- desc2022[(desc2022$Phylo=='Over') | (desc2022$SpRich==1),]
model_descover <- glm(DI_1 ~ Subblock + SpRich, data=descover)
summary(model_descover, type='2')

descund <- desc2022[(desc2022$Phylo=='Under'),]
model_descund <- glm(DI_1 ~ Subblock + SpRich, data=descund)
summary(model_descund, type='2')

ggplot(desc2022, aes(x=log(SpRich),y=DI_1, color=PhyloFam))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# plnt sp rich # plot 2 different lines for precip
ggplot(desc2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="black")+
  labs(title="Desmodium DI in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "Disease Incidence") +
  scale_linetype_manual()+
  stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))
#ggsave(desc1, filename="descan_SpRich.png", path = "figures", scale = 1, width = 4, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# for meta
DES50 <- desc2022[(desc2022$Precip=='50%'),]
mm_DES50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DES50)
summary(mm_DES50)
emmeans(mm_DES50, specs=~PhyloFam:SpRich) %>% as.data.frame()

DES150 <- desc2022[(desc2022$Precip=='150%'),]
mm_DES150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=DES150)
summary(mm_DES150)
emmeans(mm_DES150, specs=~PhyloFam:SpRich) %>% as.data.frame()

desund <- desc2022[(desc2022$PhyloFam=='Fab'),] # n 216
desov <- desc2022[(desc2022$PhyloFam=='Multi_fam'),] # n 194

# AMOCAN
amo2022 <- DI_12[which(DI_12$Species=='AMOCAN'),]
# RUN mixed effects model
model_AMO <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=amo2022)
anova(model_AMO, type='3') # phylo
AMO_out <- as.data.frame(anova(model_AMO, type='3'))
write_xlsx(AMO_out, "AMO_out.xlsx")

amoover <- amo2022[(amo2022$Phylo=='Over') | (amo2022$SpRich==1),]
model_amoover <- glm(DI_1 ~ Subblock + SpRich, data=amoover)
summary(model_amoover, type='2')

amound <- amo2022[(amo2022$Phylo=='Under'),]
model_amound <- glm(DI_1 ~ Subblock + SpRich, data=amound)
summary(model_amound, type='2')

ggplot(amo2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

emmeans(model2_AMO, specs=~Precip:Year) %>% as.data.frame() %>%
  ggplot(.,aes(x=Precip,color=Year,y=emmean))+
  geom_point()+
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))

# for meta
amo50 <- amo2022[(amo2022$Precip=='50%'),]
mm_amo50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=amo50)
summary(mm_amo50)
emmeans(mm_amo50, specs=~PhyloFam:SpRich) %>% as.data.frame()

amo150 <- amo2022[(amo2022$Precip=='150%'),]
mm_amo150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=amo150)
summary(mm_amo150)
emmeans(mm_amo150, specs=~PhyloFam:SpRich) %>% as.data.frame()

amound <- amo2022[(amo2022$PhyloFam=='Fab'),] # n 162
amoov <- amo2022[(amo2022$PhyloFam=='Multi_fam'),] # n 132

# DESILL
desi2022 <- DI_12[which(DI_12$Species=='DESILL'),]
# RUN mixed effects model
model_desi <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=desi2022)
anova(model_desi, type='3')
DESI_out <- as.data.frame(anova(model_desi, type='3'))
write_xlsx(DESI_out, "DESI_out.xlsx")

sprich_desi <- lm(DI_1 ~ Subblock + SpRich, data=desi2022)
summary(sprich_desi)

# for meta
desi50 <- desi2022[(desi2022$Precip=='50%'),]
mm_desi50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=desi50)
summary(mm_desi50)
emmeans(mm_desi50, specs=~PhyloFam:SpRich) %>% as.data.frame()

desi150 <- desi2022[(desi2022$Precip=='150%'),]
mm_desi150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=desi150)
summary(mm_desi150)
emmeans(mm_desi150, specs=~PhyloFam:SpRich) %>% as.data.frame()

desiund <- desi2022[(desi2022$PhyloFam=='Fab'),] # n 230
desiov <- desi2022[(desi2022$PhyloFam=='Multi_fam'),] # n 216

#### Poa ####
# SCHSCO
sch2022 <- DI_12[which(DI_12$Species=='SCHSCO'),]
# RUN mixed effects model
model_sch <- lmer(DI_1 ~ Subblock + Year+ SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=sch2022)
anova(model_sch, type='3') # precip
SCH_out <- as.data.frame(anova(model_sch, type='3'))
write_xlsx(SCH_out, "SCH_out.xlsx")

sch50 <- sch2022[(sch2022$Precip=='A'),]
model_sch50 <- glm(DI_1 ~ Subblock + SpRich, data=sch50)
summary(model_sch50, type='2')

sch150 <- sch2022[(sch2022$Precip=='B'),]
model_sch150 <- glm(DI_1 ~ Subblock + SpRich, data=sch150)
summary(model_sch150, type='2')

ggplot(sch2022, aes(x=log(SpRich),y=DI_1, color=Precip))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(sch2022, aes(x=PhyloFam, y=DI_1, color=PhyloFam)) +
  geom_boxplot(fill=NA) +
  labs(title="Lil blu disease in response\nto Phylogenetic Dispersion", x="Phylogenetic Dispersion", y = "Disease Incidence")

# for meta
sch50 <- sch2022[(sch2022$Precip=='50%'),]
mm_sch50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=sch50)
summary(mm_sch50)
emmeans(mm_sch50, specs=~PhyloFam:SpRich) %>% as.data.frame()

sch150 <- sch2022[(sch2022$Precip=='150%'),]
mm_sch150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=sch150)
summary(mm_sch150)
emmeans(mm_sch150, specs=~PhyloFam:SpRich) %>% as.data.frame()

schund <- sch2022[(sch2022$PhyloFam=='Poa'),] # n 203
schov <- sch2022[(sch2022$PhyloFam=='Multi_fam'),] # n 178

# ANDGER
and2022 <- DI_12[which(DI_12$Species=='ANDGER'),]
# RUN mixed effects model
model_and <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=and2022)
anova(model_and, type='3')
AND_out <- as.data.frame(anova(model_and, type='3'))
write_xlsx(AND_out, "AND_out.xlsx")

sprich_and <- lm(DI_1 ~ Subblock + SpRich, data=and2022)
summary(sprich_and)

# for meta
and50 <- and2022[(and2022$Precip=='50%'),]
mm_and50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=and50)
summary(mm_and50)
emmeans(mm_and50, specs=~PhyloFam:SpRich) %>% as.data.frame()

and150 <- and2022[(and2022$Precip=='150%'),]
mm_and150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=and150)
summary(mm_and150)
emmeans(mm_and150, specs=~PhyloFam:SpRich) %>% as.data.frame()

andund <- and2022[(and2022$PhyloFam=='Poa'),] # n 216
andov <- and2022[(and2022$PhyloFam=='Multi_fam'),] # n 192

# BOUGRA
bo2022 <- DI_12[which(DI_12$Species=='BOUGRA'),]
# RUN mixed effects model
model_bo <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=bo2022)
anova(model_bo, type='3')
BO_out <- as.data.frame(anova(model_bo, type='3'))
write_xlsx(BO_out, "BO_out.xlsx")

sprich_bo <- lm(DI_1 ~ Subblock + SpRich, data=bo2022)
summary(sprich_bo)

# for meta
bo50 <- bo2022[(bo2022$Precip=='50%'),]
mm_bo50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=bo50)
summary(mm_bo50)
emmeans(mm_bo50, specs=~PhyloFam:SpRich) %>% as.data.frame()

bo150 <- bo2022[(bo2022$Precip=='150%'),]
mm_bo150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=bo150)
summary(mm_bo150)
emmeans(mm_bo150, specs=~PhyloFam:SpRich) %>% as.data.frame()

bound <- bo2022[(bo2022$PhyloFam=='Poa'),] # n 184
boov <- bo2022[(bo2022$PhyloFam=='Multi_fam'),] # n 166

# ELYCAN
ely2022 <- DI_12[which(DI_12$Species=='ELYCAN'),]
# RUN mixed effects model
model_ely <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip +(1|Plot) + (1|Subblock:Precip), data=ely2022)
anova(model_ely, type='3') # na
ELY_out <- as.data.frame(anova(model_ely, type='3'))
write_xlsx(ELY_out, "ELY_out.xlsx")

sprich_ely <- glm(DI_1 ~ Subblock + SpRich, data=ely2022)
summary(sprich_ely)

ggplot(ely2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(ely2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="black")+
  labs(title="ELYCAN DI in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "Disease Incidence") +
  scale_linetype_manual()+
  stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(ely2022, aes(x=PhyloFam, y=DI_1, color=PhyloFam)) +
  geom_boxplot(fill=NA) +
  labs(title="elycan disease in response\nto Phylogenetic Dispersion", x="Phylogenetic Dispersion", y = "Disease Incidence")

# for meta
ely50 <- ely2022[(ely2022$Precip=='50%'),]
mm_ely50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=ely50)
summary(mm_ely50)
emmeans(mm_ely50, specs=~PhyloFam:SpRich) %>% as.data.frame()

ely150 <- ely2022[(ely2022$Precip=='150%'),]
mm_ely150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=ely150)
summary(mm_ely150)
emmeans(mm_ely150, specs=~PhyloFam:SpRich) %>% as.data.frame()

elyund <- ely2022[(ely2022$PhyloFam=='Poa'),] # n 188
elyov <- ely2022[(ely2022$PhyloFam=='Multi_fam'),] # n 125

# PANVIR
pan2022 <- DI_12[which(DI_12$Species=='PANVIR'),]
# RUN mixed effects model
model_pan <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=pan2022)
anova(model_pan, type='3') # na
PAN_out <- as.data.frame(anova(model_pan, type='3'))
write_xlsx(PAN_out, "PAN_out.xlsx")

sprich_pan <- lm(DI_1 ~ Subblock + SpRich, data=pan2022)
summary(sprich_pan)

ggplot(pan2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=glm)  + scale_linetype_manual() + stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

ggplot(pan2022, aes(x=log(SpRich),y=DI_1))+
  geom_smooth(method=lm, color="black")+
  labs(title="Panvir DI in response\nto Plant Species Richness", x="Log transformed plant species richness", y = "Disease Incidence") +
  scale_linetype_manual()+
  stat_poly_line() +
  stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# for meta
pan50 <- pan2022[(pan2022$Precip=='50%'),]
mm_pan50 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=pan50)
summary(mm_pan50)
emmeans(mm_pan50, specs=~PhyloFam:SpRich) %>% as.data.frame()

pan150 <- pan2022[(pan2022$Precip=='150%'),]
mm_pan150 <- lmer(DI_1 ~ Year + SpRich + PhyloFam + (1|Plot), data=pan150)
summary(mm_pan150)
emmeans(mm_pan150, specs=~PhyloFam:SpRich) %>% as.data.frame()

panund <- pan2022[(pan2022$PhyloFam=='Poa'),] # n 240
panov <- pan2022[(pan2022$PhyloFam=='Multi_fam'),] # n 167


# 2023 ----
setwd("C:/Users/haley/OneDrive/Documents/KU/DI/2023")
DI_3 <- read.csv("DI_2023-wmeta.csv")
head(DI_3)
DI_3 <- DI_3[,-c(11,12)]

DI3_mod <- lmer(DI ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo:Phylo + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_3)
anova(DI3_mod, type="3")

DI_3$SpRich <- as.factor(DI_3$SpRich)
sprich3 <- lmer(DI ~ Subblock + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_3)
anova(sprich3, type='3')
yr3sprich <- emmeans(sprich3, specs=~Species:SpRich, pbkrtest.limit = 6367)
yr3sprich <- as.data.frame(yr3sprich)
DI_3$SpRich <- as.numeric(DI_3$SpRich)

phylo3 <- as.data.frame(emmeans(DI3_mod, specs=~Phylo:Species, pbkrtest.limit = 6367))
write_xlsx(as.data.frame(phylo3), "phylo3.xlsx")

ggplot(phylo3, aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')), color=Species, y=emmean)) + geom_point(size=3, position=position_dodge(width=0.5)) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL), width=0.5, size=1, position=position_dodge(width=0.5)) + labs(title="Dilution with plant family richness 2023", x="Plant family richness", y = "Mean disease incidence by species") + facet_wrap(~factor(Species), ncol=4, nrow=5)

### Aster ----
# silint
DI_SILINT3 <- DI_3[which(DI_3$Species=='SILINT'),]
# model with plot as random effect
model_sil3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SILINT3)
anova(model_sil3, type='3') # dropping highest order interaction
write_xlsx(as.data.frame(anova(model_sil3, type='3')), "SIL3_out.xlsx")

# glm
model_sil <- glm(DI ~ Subblock + SpRich, data=DI_SILINT3)
summary(model_sil, type='2')

ggplot(DI_SILINT3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# CORTIN
DI_COR3 <- DI_3[which(DI_3$Species=='CORTIN'),]
# RUN mixed effects model
model_COR3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_COR3)
anova(model_COR3, type='3')
write_xlsx(as.data.frame(anova(model_COR3, type='3')), "COR3_out.xlsx")

# glm
model_cor <- glm(DI ~ Subblock + SpRich, data=DI_COR3)
summary(model_cor, type='2')

ggplot(DI_COR3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# LIAPYC
DI_LIA3 <- DI_3[which(DI_3$Species=='LIAPYC'),]
# RUN mixed effects model
model_LIA3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_LIA3)
anova(model_LIA3, type='3')
write_xlsx(as.data.frame(anova(model_LIA3, type='3')), "LIA3_out.xlsx")

LIAover <- DI_LIA3[(DI_LIA3$Phylo=='Multi_fam') | (DI_LIA3$Species==1),]
# overdisp w mono
model_LIAover <- glm(DI ~ Subblock + SpRich, data=LIAover)
summary(model_LIAover, type='2')

ggplot(LIAover, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

LIAunder <- DI_LIA3[(DI_LIA3$Phylo=='Single_fam'),]
# underdisp w mono
model_LIAunder <- glm(DI ~ Subblock + SpRich, data=LIAover)
summary(model_LIAunder, type='2')

ggplot(LIAunder, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# HELMOL
DI_HEL3 <- DI_3[which(DI_3$Species=='HELMOL'),]
# RUN mixed effects model
model_HEL3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_HEL3)
anova(model_HEL3, type='3')
write_xlsx(as.data.frame(anova(model_HEL3, type='3')), "HEL3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_HEL3), type='2')

ggplot(DI_HEL3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# EUPALT
DI_EUP3 <- DI_3[which(DI_3$Species=='EUPALT'),]
# RUN mixed effects model
model_EUP3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_EUP3)
anova(model_EUP3, type='3') # SpRich, phylofam, precip, plnsprich*phylo, SpRich*precip
write_xlsx(as.data.frame(anova(model_EUP3, type='3')), "EUP3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_EUP3), type='2')

ggplot(DI_EUP3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# ECHPAL
DI_ECH3 <- DI_3[which(DI_3$Species=='ECHPAL'),]
# RUN mixed effects model
model_ECH3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ECH3)
anova(model_ECH3, type='3')
write_xlsx(as.data.frame(anova(model_ECH3, type='3')), "ECH3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_ECH3), type='2')

ggplot(DI_ECH3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

### Fab ----
# DALPUR
DI_DALP3 <- DI_3[which(DI_3$Species=='DALPUR'),]
# RUN mixed effects model
model_DALP3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALP3)
anova(model_DALP3, type='3')
write_xlsx(as.data.frame(anova(model_DALP3, type='3')), "DALP3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_DALP3), type='2')

ggplot(DI_DALP3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# DALCAN
DI_DALC3 <- DI_3[which(DI_3$Species=='DALCAN'),]
# RUN mixed effects model
model_DALC3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DALC3)
anova(model_DALC3, type='3') # sprich
write_xlsx(as.data.frame(anova(model_DALC3, type='3')), "DALC3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_DALC3), type='2')

ggplot(DI_DALC3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# CHAFAS
DI_CHA3 <- DI_3[which(DI_3$Species=='CHAFAS'),]
# RUN mixed effects model
model_CHA3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_CHA3)
anova(model_CHA3, type='3')
write_xlsx(as.data.frame(anova(model_CHA3, type='3')), "CHA3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_CHA3), type='2')

ggplot(DI_CHA3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# DESCAN
DI_DESC3 <- DI_3[which(DI_3$Species=='DESCAN'),]
# RUN mixed effects model
model_desc3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESC3)
anova(model_desc3, type='3')
write_xlsx(as.data.frame(anova(model_desc3, type='3')), "DESC3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_DESC3), type='2')

ggplot(DI_DESC3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# AMOCAN
DI_AMO3 <- DI_3[which(DI_3$Species=='AMOCAN'),]
# RUN mixed effects model
model_AMO3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AMO3)
anova(model_AMO3, type='3')
write_xlsx(as.data.frame(anova(model_AMO3, type='3')), "AMO3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_AMO3), type='2')

ggplot(DI_AMO3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# DESILL
DI_DESI3 <- DI_3[which(DI_3$Species=='DESILL'),]
# RUN mixed effects model
model_desi3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_DESI3)
anova(model_desi3, type='3')
write_xlsx(as.data.frame(anova(model_desi3, type='3')), "DESI3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_DESI3), type='2')

ggplot(DI_DESI3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

### Poa ----
# ELYCAN
DI_ELY3 <- DI_3[which(DI_3$Species=='ELYCAN'),]
# RUN mixed effects model
model_ely3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_ELY3)
anova(model_ely3, type='3')
write_xlsx(as.data.frame(anova(model_ely3, type='3')), "ELY3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_ELY3), type='2')

ggplot(DI_ELY3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# ANDGER
DI_AND3 <- DI_3[which(DI_3$Species=='ANDGER'),]
# RUN mixed effects model
model_and3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_AND3)
anova(model_and3, type='3')
write_xlsx(as.data.frame(anova(model_and3, type='3')), "AND3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_AND3), type='2')

ggplot(DI_AND3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# SCHSCO
DI_SCH3 <- DI_3[which(DI_3$Species=='SCHSCO'),]
# RUN mixed effects model
model_sch3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_SCH3)
anova(model_sch3, type='3') # precip by phylofam
write_xlsx(as.data.frame(anova(model_sch3, type='3')), "SCH3_out.xlsx")

# PRECIP INTERACTION
SCH50 <- DI_SCH3[(DI_SCH3$Precip=='50%'),]
summary(glm(DI ~ Subblock + SpRich, data=SCH50), type='2')
ggplot(SCH50, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

SCH150 <- DI_SCH3[(DI_SCH3$Precip=='150%'),]
summary(glm(DI ~ Subblock + SpRich, data=SCH150), type='2')
ggplot(SCH150, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# PANVIR
DI_PAN3 <- DI_3[which(DI_3$Species=='PANVIR'),]
# RUN mixed effects model
model_pan3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_PAN3)
anova(model_pan3, type='3')
write_xlsx(as.data.frame(anova(model_pan3, type='3')), "PAN3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_PAN3), type='2')

ggplot(DI_PAN3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))

# BOUGRA
DI_BO3 <- DI_3[which(DI_3$Species=='BOUGRA'),]
# RUN mixed effects model
model_bo3 <- lmer(DI ~ Subblock + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=DI_BO3)
anova(model_bo3, type='3')
write_xlsx(as.data.frame(anova(model_bo3, type='3')), "BO3_out.xlsx")

# glm
summary(glm(DI ~ Subblock + SpRich, data=DI_BO3), type='2')

ggplot(DI_BO3, aes(x=log(SpRich),y=DI)) + geom_smooth(method=glm) + scale_linetype_manual() + stat_poly_line() + stat_poly_eq(aes(label = paste(after_stat(eq.label), after_stat(rr.label), sep = "*\", \"*")))


# 1, 2, 3 ----
# Foliar pathogen dilution with species and family richness is common and consequential for productivity

#setwd("C:/Users/haley/OneDrive - University of Kansas/DI")
setwd("~/KU/DI")
DI_123 <- read.csv("DiseaseIncidence123.csv")
head(DI_123)
DI_123 <- na.omit(DI_123)
uniquesp <- read.csv("UniqueSppCombination.csv")
head(uniquesp)
uniquesp$Plot <- uniquesp$PLOTNO

DI_123_u <- left_join(DI_123, uniquesp, by="Plot")

mod123 <- lmer(DI_1 ~ Subblock + Year + Species + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + Species:SpRich + Species:Phylo + Species:Precip + + (1|UniqSppComb) + (1|Plot) + (1|Subblock:Precip), data=DI_123_u)
summary(mod123)
anova(mod123, test = "F") # get F statistic

# species as random effect
sprand123 <- lmer(DI_1 ~ Subblock + Year + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + (1|UniqSppComb) + (1|Species:SpRich) + (1|Plot) + (1|Subblock:Precip) + (1|Species) + (1|Species:Phylo) + (1|Species:Precip), data=DI_123_u)
summary(sprand123)
anova(sprand123, test = "F") # get F statistic

# species and yr as random
spyrrand <- lmer(DI_1 ~ Subblock + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + (1|Species:SpRich) + (1|Plot) + (1|Subblock:Precip) + (1|Species) + (1|Species:Phylo) + (1|Species:Precip) + (1|Year) + (1|Year:SpRich) + (1|Year:Phylo) + (1|Year:Precip), data=DI_123)
anova(spyrrand, type='3')

# add to fig for 2021
sprichfig123 <-  ggplot(yr1sprich, aes(x=SpRich,y=emmean)) + geom_point(color="purple")+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_smooth(data = DI, color= "purple", method="lm", se=F, aes(x=SpRich, y=DI_1)) + theme(legend.position="none") + xlab("Plant species richness") + ylab("Mean disease incidence by species") + ggtitle("Dilution with plant species richness across 2021-2023") + geom_smooth(data = DI_2, color= "darkslategrey", method="lm", se=F, aes(x=SpRich, y=DI_1)) + geom_point(data=yr2sprich, color="darkslategrey", aes(x=SpRich,y=emmean)) + geom_smooth(data = DI_3, color= "turquoise", method="lm", se=F, aes(x=SpRich, y=DI)) + geom_point(data=yr3sprich, color="turquoise", aes(x=SpRich,y=emmean)) +
  theme(panel.background = element_rect(fill='transparent'),
    plot.background = element_rect(fill='transparent', color=NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.background = element_rect(fill='transparent'),
    legend.box.background = element_rect(fill='transparent'))
#geom_smooth(data = DI_12, color= "purple", method="lm", se=F, aes(x=SpRich, y=DI_1))
sprichfig123
ggsave(sprichfig123, filename="sprichfig123_noback.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE, bg='transparent')

sprichfig123_all <- ggplot(as.data.frame(yr1sprich), aes(x=SpRich,y=emmean)) + geom_point(color="purple")+ geom_smooth(data = DI, color= "purple", method="lm", se=T, aes(x=SpRich, y=DI_1)) + theme(legend.position="none") + xlab("Plant species richness") + ylab("Mean disease incidence by species") + ggtitle("Dilution with plant species richness across 2021-2023") + geom_smooth(data = DI_2, color= "darkslategrey", method="lm", se=T, aes(x=SpRich, y=DI_1)) + geom_point(data=as.data.frame(yr2sprich), color="darkslategrey", aes(x=SpRich,y=emmean)) + geom_smooth(data = DI_3, color= "turquoise", method="lm", se=T, aes(x=SpRich, y=DI)) + geom_point(data=as.data.frame(yr3sprich), color="turquoise", aes(x=SpRich,y=emmean))
sprichfig123_all
ggsave(sprichfig123_all, filename="sprichfig123_all2.png", path = "figures", scale = 1, width = 8, height = 5, units ="in", dpi = 300, limitsize = TRUE, bg='transparent')

# phylofam fig
phylo123_full <- as.data.frame(emmeans(mod123, specs=~Phylo:Species, pbkrtest.limit = 9000))

phylo123 <- read.csv("phylo123-2023.csv")
head(phylo123)
phylo123$Year <- as.factor(phylo123$Year)
str(phylo123)

phylofig123 <- ggplot(phylo123, aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')), color=Year, y=emmean)) + geom_point(size=3, aes(color=Year), position=position_dodge(width=0.5)) + scale_color_manual(values=c("purple","darkslategrey", "turquoise")) + facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL, color=Year), width=0.5, size=1, position=position_dodge(width=0.5)) + labs(title="Dilution with plant family richness across 2021-2023", x="Plant family richness", y = "Mean disease incidence by species")
phylofig123
ggsave(phylofig123, filename="phylofig123-2023.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)

library(Rmisc)
str(DI_123)
meanphylo <- summarySE(DI_123, measurevar="DI_1", groupvars=c("Phylo", "Year"))
str(meanphylo)
meanphylo$upperCI <- meanphylo$DI_1 + meanphylo$ci
meanphylo$lowerCI <- meanphylo$DI_1 - meanphylo$ci
meanphylo$Year <- as.character(meanphylo$Year)
phylofig123_all <- ggplot(meanphylo, aes(x=factor(Phylo, level=c('Single_fam','Multi_fam')), color=Year, y=DI_1)) + geom_point(size=3, aes(color=Year), position=position_dodge(width=0.5)) + scale_color_manual(values=c("purple","darkslategrey", "turquoise")) + geom_errorbar(aes(ymin=lowerCI,ymax=upperCI, color=Year), width=0.5, size=1, position=position_dodge(width=0.5)) + labs(title="Dilution with plant family richness across 2021-2023", x="Plant family richness", y = "Mean disease incidence by species")

ggsave(phylofig123_all, filename="phylofig123-all.png", path = "figures", scale = 1, width = 8, height = 5, units ="in", dpi = 300, limitsize = TRUE)

# make fig for precip, what's the trend here?
precip2 <- emmeans(yr2, specs=~Species:Precip, pbkrtest.limit = 6367) %>% as.data.frame()
precipfig <- ggplot(.,aes(x=factor(Precip, level=c('50%','150%')),color=Precip,y=emmean))+
  geom_point() + scale_color_manual(values=c('skyblue','red'))+ facet_wrap(~factor(Species, levels=c('CORTIN','ECHPAL','EUPALT','HELMOL','LIAPYC','SILINT','AMOCAN','CHAFAS','DALCAN','DALPUR','DESCAN','DESILL','ANDGER','BOUGRA','ELYCAN','PANVIR','SCHSCO')), ncol=6, nrow=3) +
  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL)) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  labs(title="Disease Incidence Response to Precip by Species", x="Precipiation Treatment", y = "Mean Disease Incidence") + theme(legend.position="none")
ggsave(precipfig, filename="precip-byfam.png", path = "figures", scale = 1, width = 15, height = 9, units ="in", dpi = 300, limitsize = TRUE)


#### Aster ####
DI_123$SpRich <- as.numeric(DI_123$SpRich)
# SILINT
SILINT123 <- DI_123[which(DI_123$Species=='SILINT'),]
# model with plot as random effect
model_sil123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=SILINT123)
anova(model_sil123, type='3') # SpRich, phylofam, path sp
SIL123_out <- as.data.frame(anova(model_sil123, type='3'))
write_xlsx(SIL123_out, "SIL123_out.xlsx")


# LIAPYC
liapyc123 <- DI_123[which(DI_123$Species=='LIAPYC'),]
# RUN mixed effects model
model_LIA123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=liapyc123)
anova(model_LIA123, type='3') # SpRich, SpRich*precip
LIA123_out <- as.data.frame(anova(model_LIA123, type='3'))
write_xlsx(LIA123_out, "LIA123_out.xlsx")


# EUPALT
eup123 <- DI_123[which(DI_123$Species=='EUPALT'),]
# RUN mixed effects model
model_EUP123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:Precip + SpRich:PhyloFam + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=eup123)
anova(model_EUP123, type='3') # SpRich, phylofam, precip, plnsprich*phylo, SpRich*precip
EUP123_out <- as.data.frame(anova(model_EUP123, type='3'))
write_xlsx(EUP123_out, "EUP123_out.xlsx")


# CORTIN
cor123 <- DI_123[which(DI_123$Species=='CORTIN'),]
# RUN mixed effects model
model_COR123 <- lmer(DI_1 ~ Subblock + Year + SpRich + Phylo + Precip + SpRich:Phylo + SpRich:Precip + Phylo:Precip + (1|Plot) + (1|Subblock:Precip), data=cor123)
anova(model_COR123, type='3')
COR123_out <- as.data.frame(anova(model_COR123, type='3'))
write_xlsx(COR123_out, "COR123_out.xlsx")


# ECHPAL
ech123 <- DI_123[which(DI_123$Species=='ECHPAL'),]
# RUN mixed effects model
model_ECH123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:Precip + SpRich:PhyloFam + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=ech123)
anova(model_ECH123, type='3') # na
ECH_out <- as.data.frame(anova(model_ECH123, type='3'))
write_xlsx(ECH_out123, "ECH123_out.xlsx")


# HELMOL
hel123 <- DI_123[which(DI_123$Species=='HELMOL'),]
# RUN mixed effects model
model_HEL123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=hel123)
anova(model_HEL123, type='3')
HEL123_out <- as.data.frame(anova(model_HEL123, type='3'))
write_xlsx(HEL123_out, "HEL123_out.xlsx")


#### Fab ####
# CHAFAS
cha123 <- DI_123[which(DI_123$Species=='CHAFAS'),]
# RUN mixed effects model
model_CHA123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=cha123)
anova(model_CHA123, type='3') # na
CHA123_out <- as.data.frame(anova(model_CHA123, type='3'))
write_xlsx(CHA123_out, "CHA123_out.xlsx")


# DALPUR
dalp123 <- DI_123[which(DI_123$Species=='DALPUR'),]
#dalp2022$Year <- as.factor(dalp2022$Year)
# RUN mixed effects model
model_DALP123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=dalp123)
anova(model_DALP123, type='3') # phylofam
DALP123_out <- as.data.frame(anova(model_DALP123, type='3'))
write_xlsx(DALP123_out, "DALP123_out.xlsx")


# DALCAN
dalc123 <- DI_123[which(DI_123$Species=='DALCAN'),]
# RUN mixed effects model
model_DALC123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=dalc123)
anova(model_DALC123, type='3') # SpRich, phylofam, phylo*precip
DALC123_out <- as.data.frame(anova(model_DALC123, type='3'))
write_xlsx(DALC123_out, "DALC123_out.xlsx")


# DESCAN
desc123 <- DI_123[which(DI_123$Species=='DESCAN'),]
# RUN mixed effects model
model_desc123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=desc123)
anova(model_desc123, type='3') # SpRich, SpRich*phylofam
DESC123_out <- as.data.frame(anova(model_desc123, type='3'))
write_xlsx(DESC123_out, "DESC123_out.xlsx")


# AMOCAN
amo123 <- DI_123[which(DI_123$Species=='AMOCAN'),]
# RUN mixed effects model
model_AMO123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=amo123)
anova(model_AMO123, type='3') # phylo
AMO123_out <- as.data.frame(anova(model_AMO123, type='3'))
write_xlsx(AMO123_out, "AMO123_out.xlsx")

# DESILL
desi123 <- DI_123[which(DI_123$Species=='DESILL'),]
# RUN mixed effects model
model_desi123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=desi123)
anova(model_desi123, type='3')
DESI123_out <- as.data.frame(anova(model_desi123, type='3'))
write_xlsx(DESI123_out, "DESI123_out.xlsx")


#### Poa ####
# SCHSCO
sch123 <- DI_123[which(DI_123$Species=='SCHSCO'),]
# RUN mixed effects model
model_sch123 <- lmer(DI_1 ~ Subblock + Year+ SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=sch123)
anova(model_sch123, type='3') # precip
SCH123_out <- as.data.frame(anova(model_sch123, type='3'))
write_xlsx(SCH123_out, "SCH123_out.xlsx")


# ANDGER
and123 <- DI_123[which(DI_123$Species=='ANDGER'),]
# RUN mixed effects model
model_and123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=and123)
anova(model_and123, type='3')
AND123_out <- as.data.frame(anova(model_and123, type='3'))
write_xlsx(AND123_out, "AND123_out.xlsx")


# BOUGRA
bo123 <- DI_123[which(DI_123$Species=='BOUGRA'),]
# RUN mixed effects model
model_bo123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=bo123)
anova(model_bo123, type='3')
BO123_out <- as.data.frame(anova(model_bo123, type='3'))
write_xlsx(BO123_out, "BO123_out.xlsx")


# ELYCAN
ely123 <- DI_123[which(DI_123$Species=='ELYCAN'),]
# RUN mixed effects model
model_ely123 <- lmer(DI_1 ~ Subblock +Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip +(1|Plot) + (1|Subblock:Precip), data=ely123)
anova(model_ely123, type='3') # na
ELY123_out <- as.data.frame(anova(model_ely123, type='3'))
write_xlsx(ELY123_out, "ELY123_out.xlsx")


# PANVIR
pan123 <- DI_123[which(DI_123$Species=='PANVIR'),]
# RUN mixed effects model
model_pan123 <- lmer(DI_1 ~ Subblock + Year + SpRich + PhyloFam + Precip + SpRich:PhyloFam + SpRich:Precip + PhyloFam:Precip + (1|Plot) + (1|Subblock:Precip), data=pan123)
anova(model_pan123, type='3') # na
PAN123_out <- as.data.frame(anova(model_pan123, type='3'))
write_xlsx(PAN123_out, "PAN123_out.xlsx")

# new calculation ----
setwd("~/KU/Bever_Lab/Dimensions/4A/DI")
rawPR <- read.csv("DI_calculation_newPR_long.csv", header=T)
head(rawPR)

setwd("C:/Users/haley/OneDrive/Documents/KU/DI")
plantprop <- read.csv("Dimensions4a_PropBiomass_2021-2023.csv")
head(plantprop)

rawPR_wprop <- left_join(rawPR, plantprop, by=c("PLOTNO","SPPID","Year"))

rawPR_wprop2 <- rawPR_wprop %>%
  mutate(
    avgplotDI = case_when(
      SpRich == 1 ~ avgDImono,
      SpRich == 2 ~ avgDI2sp,
      SpRich == 3 ~ avgDI3sp,
      SpRich == 5 ~ avgDI5sp,
      SpRich == 6 ~ avgDI6sp,
      TRUE ~ NA_real_   # fallback if SpRich has other values
    )
  )

rawPR_wprop2$delta_DI <- rawPR_wprop2$avgDImono - rawPR_wprop2$avgplotDI
rawPR_wprop2 <- rawPR_wprop2 %>%
  mutate(delta_DI = ifelse(avgDImono <= 0, 0, delta_DI))
rawPR_wprop2$delta_DIprop <- rawPR_wprop2$delta_DI*rawPR_wprop2$PROPORTION
write.csv(rawPR_wprop2, "delta_DI_16oct2025.csv")

# average DI in monoculture per species
#mono_avg <- DI_123 %>%
#  filter(SpRich == 1) %>%
#  group_by(Species, Year) %>%
#  summarise(avg_DI_mono = mean(DI_1, na.rm = TRUE), .groups = "drop")
#mono_avg$SPPID <- mono_avg$Species

#rawPR_wprop_wmono <- left_join(rawPR_wprop2, mono_avg, by=c("SPPID", "Year"))
#head(rawPR_wprop_wmono)

#rawPR_wprop_wmono$delta_DI <- rawPR_wprop_wmono$avgplotDI - rawPR_wprop_wmono$avg_DI_mono
#rawPR_wprop_wmono2 <- rawPR_wprop_wmono %>%
#  mutate(delta_DI = ifelse(avgplotDI <= 0, 0, delta_DI))

#head(rawPR_wprop_wmono2)
#write.csv(rawPR_wprop_wmono2, "delta_DI_7oct2025.csv")

#  sum (pi*(difference in average disease of that species in the plot from that species in monoculture))/sum(pi)

rawPR_wprop2 <- read.csv("delta_DI_16oct2025.csv")
PR_df <- rawPR_wprop2 %>%
  group_by(Year, PLOTNO) %>%
  summarise(
    newPR = sum(delta_DIprop, na.rm = TRUE),
    .groups = "drop"
  )

# sum prop

PR_df$Year <- as.character(PR_df$Year)

# PR predict comp -----
setwd("C:/Users/haley/OneDrive/Documents/KU/DI")
Dilutioncorr <- read.csv("Jul2021-Comp-FoliarDilution21-23wPDQ_8Aug2025.csv")
head(Dilutioncorr)
Dilutioncorr <- Dilutioncorr[,-10]

dil_long <- Dilutioncorr %>%
  pivot_longer(
    cols = starts_with("logCE_"), # all CE columns
    names_to = "Year", # new column for year
    names_prefix = "logCE_", # remove "CE_" from names
    values_to = "CE" # new column for values
  )

long_comb <- left_join(dil_long, PR_df, by=c("PLOTNO","Year"))
write.csv(long_comb, "newPR_16oct2025.csv")

long_comb <- read.csv("newPR_16oct2025.csv")
long_comb$PR_df <- long_comb$newPR

long_comb_wunique <- left_join(long_comb, uniquesp, by="PLOTNO")

comb1 <- glm(CE ~ path_PDq + otherfung_PDq + Precip, long_comb_wunique, family=gaussian)
summary(comb1)
anova(comb1, test = "F")

cor.test(long_comb_wunique$path_PDq, long_comb_wunique$otherfung_PDq)

path1 <- glm(CE ~ path_PDq, long_comb_wunique, family=gaussian)
summary(path1)


newPR_mod <- glm(CE ~ log10(newPR+1) + Year + UniqSppComb + Precip, long_comb_wunique, family=gaussian)
summary(newPR_mod)
anova(newPR_mod, test = "F") # get F statistic

newplot <- ggplot(long_comb, aes(x=log10(newPR+1), y=CE, color=Year)) + geom_point() + geom_smooth(method=glm, level=0.95) +  labs(title="Predicted Release across years", x="Predicted Release", y = "Complementarity Effect (g/m^2)") + scale_color_manual(values=c("purple","darkslategrey","turquoise"))
ggsave(newplot, filename = "newPR_17oct2025.png", path = NULL, scale = 1, width = 8, height = 6, units = "in", dpi = 300, limitsize= TRUE)

# does species proportion predict foliar disease?
# anova(lm(PR_2021 ~ AMOCAN_bio + ANDGER_bio + BOUGRA_bio + CHAFAS_bio + CORTIN_bio + DALCAN_bio + DALPUR_bio + DESCAN_bio + DESILL_bio + ECHPAL_bio + ELYCAN_bio + EUPALT_bio + HELMOL_bio + LIAPYC_bio + PANVIR_bio + SCHSCO_bio + SILINT_bio, Dilutioncorr)) # this is 2020 biomass data

# 2021
PR21 <- ggplot(Dilutioncorr, aes(x=PR_2021, y=logCE_2021)) + geom_point() + geom_smooth(method=glm, level=0.95) +  labs(title="2021", x="Predicted Pathogen Release", y = "Complementarity Effect (g/m^2)")
anova(lm(logCE_2021 ~ PR_2021, Dilutioncorr)) # 0.07368

# 2022
PR22 <- ggplot(Dilutioncorr, aes(x=PR_2022, y=logCE_2022)) + geom_point() + geom_smooth(method=glm, level=0.95) + labs(title="2022", x="Predicted Pathogen Release", y = "Complementarity Effect (g/m^2)")
anova(lm(logCE_2022 ~ PR_2022, Dilutioncorr)) # ns 0.4264

# average
# anova(lm(CE_avg ~ PR_2021 + PR_2022, data = Dilutioncorr))
# PR12 <- ggplot(Dilutioncorr, aes(x=PR_2021, y=CE_avg)) + geom_point(color="darkgrey") + geom_smooth(method=glm, level=0.95, color="darkgrey") + ylim(-300,1000) + xlim(-.1,.2) +  labs(title="2021 & 2022", x="Predicted Pathogen Release", y = "Avg Complementarity") + geom_point(data=Dilutioncorr, color="darkslategrey", aes(x=PR_2022, y=CE_avg)) + geom_smooth(method=glm, level=0.95, aes(x=PR_2022, y=CE_avg), color="darkslategrey") + geom_point(color="darkslategrey", aes(x=PR_2022,y=CE_avg))
# PR12

# 2023
PR23 <- ggplot(Dilutioncorr, aes(x=PR_2023, y=logCE_2023)) + geom_point() + geom_smooth(method=glm, level=0.95) + labs(title="2023", x="Predicted Pathogen Release", y = "Complementarity Effect (g/m^2)")
anova(lm(logCE_2023 ~ PR_2023, Dilutioncorr)) # 3.972e-08

theme_set(theme_pubr())
PRfig <- ggarrange(PR21, PR22, PR23, labels = c("A", "B", "C"), ncol=3, nrow=1)
ggsave(PRfig, filename = "PRfig123-pdq-8Aug25.png", path = NULL, scale = 1, width = 12, height = 4, units = "in", dpi = 300, limitsize= TRUE)

# pdq interaction w PR
M2 <- long_comb_wunique[long_comb_wunique$Year=="2023",]
M2 <- M2 %>%
  dplyr::rename(PR = newPR)
anova(glm(CE ~ path_PDq + Precip, M2, family=gaussian), test = "F") # precip ns
anova(glm(CE ~ otherfung_PDq + Precip, M2, family=gaussian), test = "F") # precip 0.09

fungint <- lm(CE ~ path_PDq*PR, M2)
#fungint <- lmer(CE ~ path_PDq*PR + (1|UniqSppComb), M2)
summary(fungint)
anova(fungint, test = "F") # get F statistic
partial_r2(fungint)
pathR2 <- summary(fungint)$r.squared
#pathR2 <- r.squaredGLMM(fungint)

ip_path <- interact_plot(fungint, pred=path_PDq, modx=PR, plot.points = TRUE)
ip_path2 <- ip_path + 
  labs(title = "Sequenced Pathogens Interaction Plot",
       x = "Pathogen PDq",
       y = "Complementarity Effect (g/m^2)") +
  theme(
    legend.position = "bottom",
    text = element_text(family = "")
  ) +
  annotate("text",  x = Inf, y = Inf, 
           label = paste0("R² = ", round(pathR2, 3)),
           hjust = 1.5, vjust = 1.1,
           size = 4)


otherfungint <- lm(CE ~ otherfung_PDq*PR, M2)
#otherfungint <- lmer(CE ~ otherfung_PDq*PR + (1|UniqSppComb), M2)
summary(otherfungint)
anova(otherfungint, test = "F") # get F statistic
partial_r2(otherfungint)
otherR2 <- summary(otherfungint)$r.squared
#otherR2 <- r.squaredGLMM(otherfungint)

ip_nonpath <- interact_plot(otherfungint, pred=otherfung_PDq, modx=PR, plot.points = TRUE)
ip_nonpath2 <- ip_nonpath + 
  labs(title = "Sequenced Other Fungi Interaction Plot",
       x = "Other Fungi PDq",
       y = "Complementarity Effect (g/m^2)") +
  theme(
    legend.position = "bottom",
    text = element_text(family = "")
  ) +
  annotate("text",  x = Inf, y = Inf, 
           label = paste0("R² = ", round(otherR2, 3)),
           hjust = 1.5, vjust = 1.1,
           size = 4)

all_fungint <- lm(CE ~ path_PDq*otherfung_PDq*PR, M2)
summary(all_fungint)

ggplot(M2, aes(x=path_PDq, y=PR)) + geom_point(alpha=0.75) + geom_smooth(method=lm, level=0.95) +  labs(title="DI vs PDq", x="PDq", y = "DI") + theme(legend.position="bottom") + geom_abline(slope=1)


# transformed response
summary(lm(CE ~ sqrt(path_PDq), M2))
pathPDq_R2 <- summary(lm(CE ~ sqrt(path_PDq), M2))$r.squared

summary(lm(CE ~ sqrt(otherfung_PDq), M2))
nonpathPDq_R2 <- summary(lm(CE ~ sqrt(otherfung_PDq), M2))$r.squared

Pdq23_path <- ggplot(M2, aes(x=sqrt(path_PDq), y=CE)) + geom_point(alpha=0.75) + geom_smooth(method=lm, level=0.95) +  labs(title="Sequenced Pathogens Predict Complementarity", x="PDq - Leaf Fungal Pathogen Dilution", y = "Complementarity Effect (g/m^2)") + annotate("text",  x = Inf, y = Inf, label = paste0("R² = ", round(pathPDq_R2, 3)), hjust = 1.5, vjust = 1.1, size = 4)

Pdq23_other <- ggplot(M2, aes(x=sqrt(otherfung_PDq), y=CE)) + geom_point(alpha=0.75) + geom_smooth(method=lm, level=0.95) +  labs(title="Sequenced Other Fungi Predict Complementarity", x="PDq - Leaf Other Fungi Dilution", y = "Complementarity Effect (g/m^2)") + annotate("text",  x = Inf, y = Inf, label = paste0("R² = ", round(nonpathPDq_R2, 3)), hjust = 1.5, vjust = 1.1, size = 4)

theme_set(theme_pubr())
PDqfig <- ggarrange(Pdq23_path, Pdq23_other, ip_path2, ip_nonpath2, labels = c("A", "B", "C", "D"), ncol=2, nrow=2)
ggsave(PDqfig, filename = "PDqfig-3dec25.png", path = NULL, scale = 1, width = 10, height = 8, units = "in", dpi = 300, limitsize= TRUE)


summary(lm(logCE_2023 ~ path_PDq*otherfung_PDq, data=Dilutioncorr))

ggplot(Dilutioncorr, aes(x=sqrt(path_PDq), y=logCE_2023)) + geom_smooth(method=lm, level=0.95, color="darkred") +  labs(title="2023", x="Foliar Dilution", y = "Complementarity (g/m^2)") + geom_smooth(data = Dilutioncorr, color= "magenta", method=lm, level=0.95, aes(x=PR_2023, y=logCE_2023)) + theme(legend.position = "bottom") + geom_smooth(data = Dilutioncorr, color= "purple", method=lm, level=0.95, aes(x=PR_2022, y=logCE_2022)) + theme(legend.position = "bottom") + geom_smooth(data = Dilutioncorr, color= "turquoise", method=lm, level=0.95, aes(x=PR_2021, y=logCE_2021)) + theme(legend.position = "bottom") + ylim(2.95,3.4) + xlim(-0.15,1)

ggplot(Dilutioncorr, aes(x=sqrt(otherfung_PDq), y=logCE_2023)) + geom_point(alpha=0.75) + geom_smooth(method=lm, level=0.95, color="darkgrey") +  labs(title="Increased dilution drives complementarity", x="PDq - Foliar Fungal Dilution", y = "Complementarity (g/m^2)") + geom_smooth(data = Dilutioncorr, color= "darkred", method=lm, level=0.95, aes(x=sqrt(path_PDq), y=logCE_2023)) + geom_point(data = Dilutioncorr, color= "darkred", alpha=0.75, aes(x=sqrt(path_PDq), y=logCE_2023)) + geom_smooth(data = Dilutioncorr, color= "purple", method=lm, level=0.95, aes(x=sqrt(PR_2023), y=logCE_2023)) + geom_point(data = Dilutioncorr, color= "purple", alpha=0.75, aes(x=sqrt(PR_2023), y=logCE_2023))

hist(sqrt(Dilutioncorr$PR_2023))

hist(Dilutioncorr$otherfung_PDq)
hist(log(Dilutioncorr$otherfung_PDq))
hist(log(Dilutioncorr$otherfung_PDq + 1000))
hist(sqrt(Dilutioncorr$otherfung_PDq))
hist(sqrt(Dilutioncorr$otherfung_PDq + 1000))
hist(asin(Dilutioncorr$otherfung_PDq))

hist(Dilutioncorr$path_PDq)
hist(log(Dilutioncorr$path_PDq))
hist(log(Dilutioncorr$path_PDq + 1000))
hist(sqrt(Dilutioncorr$path_PDq))
hist(sqrt(Dilutioncorr$path_PDq + 1000))
hist(asin(Dilutioncorr$path_PDq))

summary(mod1.1<-lm(CE_23 ~ otherfung_PDq, Dilutioncorr))
summary(mod1<-lm(logCE_2023~sqrt(otherfung_PDq),data=Dilutioncorr))

shapiro.test(resid(mod1))
shapiro.test(resid(mod1.1))

summary(mod2.1<-lm(CE_23 ~ path_PDq, Dilutioncorr))
summary(mod2<-lm(logCE_2023~sqrt(path_PDq),data=Dilutioncorr))

shapiro.test(resid(mod2))
shapiro.test(resid(mod2.1))

# FD ----
setwd("C:/Users/haley/OneDrive/Documents/KU/Bever_Lab/Dimensions/4A/FoliarSequencing")
library(vegan)
library(ggplot2)
library(ggforce)

FD_fungi<-read.table("FD_fungi_OTU.txt", head=T, sep="\t") # meta data for fall illumina sequencing run, includes site info
head(FD_fungi)

# FD_nofilt <- read.table("nofilterFoliarDimFungi.txt", head=T, sep="\t")
# FD_fungtax<-read.table("taxonomy.tsv", head=T, sep="\t") # meta data for fall illumina sequencing run, includes site info
# head(FD_fungtax)
# FD_fungtax$OTU_ID <- FD_fungtax$Feature.ID
# mergetax <- merge(FD_fungtax, FD_nofilt, by="OTU_ID")
# View(mergetax)
# write.csv(mergetax, "FDnofilt_tax.csv")

FD_otus <- read.csv("FoliarFungOTU.csv")
head(FD_otus)
# 438-456 fungaltraits

FD_path <- FD_otus[FD_otus$primary_lifestyle=="plant_pathogen",] # 197 of 1632

FD_meta <- read.csv("FD_metadata.csv")
head(FD_meta)

# calculate relative abundance of pathogens/sample
FD_otus$ppath <- ifelse(FD_otus$primary_lifestyle=="plant_pathogen", "1", "0")

d <- colnames(FD_otus[,sapply(FD_otus, is.numeric)])
n<-length(d)
columns = c("pprel_ab","pprich","ppdiv") 
outputpath = data.frame(matrix(nrow = n, ncol = length(columns)))
colnames(outputpath) = columns

for(i in 1:n){
  s <- sum(FD_otus[which(FD_otus$ppath=="1"), d[i]])
  df <- as.data.frame(s)
  outputpath$pprich[i] <- df[[1]]}
for(i in 1:n){
  s <- sum(FD_otus[which(FD_otus$ppath=="1"), d[i]])/sum(FD_otus[,d[i]])
  df <- as.data.frame(s)
  outputpath$pprel_ab[i] <- df[[1]]}
for(i in 1:n){
  s <- diversity(FD_otus[which(FD_otus$ppath=="1"), d[i]])
  df <- as.data.frame(s)
  outputpath$ppdiv[i] <- df[[1]]}

outputpath$Sample <- d # now you have a dataframe with sample ID as one column and relative abundance of rhizobia reads as the other column

FD_meta$pprel_ab <- outputpath$pprel_ab
str(FD_meta)
FD_meta$SPPNO <- as.numeric(FD_meta$SPPNO)

summary(lm(pprel_ab ~ SUBBLOCK + SPPNO + PLNTFAM, FD_meta)) # na
ggplot(FD_meta, aes(x=SPPNO, y=pprel_ab)) + geom_smooth()

# look for alternaria and Curvularia
alternaria <- FD_path[FD_path$Genus=="Alternaria",]
FD_meta$alternaria <- t(alternaria[,-c(1,424:442)])
summary(lm(alternaria ~ SPPNO + PLNTFAM:SPPID, FD_meta))
ggplot(FD_meta, aes(x=SPPNO, y=alternaria, color=PLNTFAM)) + geom_smooth()

curvularia <- FD_path[FD_path$Genus=="Curvularia",-c(1,424:442)]
curvularia_tot <- colSums(curvularia)
curv_new <- data.frame(colnames(curvularia), curvularia_tot)
tcurv_new <- t(curv_new)

FD_meta$curvularia <- tcurv_new[-1,]
summary(lm(curvularia ~ SPPNO + PLNTFAM:SPPID, FD_meta))
ggplot(FD_meta, aes(x=SPPNO, y=alternaria, color=PLNTFAM)) + geom_smooth()

# look at whole community dissimilarity across plots
# 1-390 all plots, individual species per plot
FD_pathOTU <- FD_path[,-c(390:442)]
rownames(FD_pathOTU) <- FD_pathOTU$OTU_ID
FD_pathOTU$OTU_ID <- NULL
FD_pathOTU_no0 <- FD_pathOTU[rowSums(FD_pathOTU[, -1])>0, ]
FD_pathOTUt <- t(FD_pathOTU_no0)
raremax <- min(rowSums(FD_pathOTUt))
FD_pathOTU_row <- FD_pathOTUt[rowSums(FD_pathOTUt[, -1])>0, ]
FD_pathOTU_0 <- FD_pathOTUt[rowSums(FD_pathOTUt[, -1])<1, ]
list(rownames(FD_pathOTU_0))

FD_pathBC_all <- vegdist(FD_pathOTU_row, method="bray")
FD_pathmeta <- read.csv("FD_metadata_pathno0.csv")
adonis2(FD_pathBC_all ~ SUBBLOCK + RAIN + SPPNO + PLNTFAM, FD_pathmeta)

bray_curtis_pcoa_all <- ecodist::pco(FD_pathBC_all)
bray_curtis_pcoa_df_all <- data.frame(pcoa1 = bray_curtis_pcoa_all$vectors[,1], 
                                      pcoa2 = bray_curtis_pcoa_all$vectors[,2])
bray_curtis_pcoa_df_all_wmeta <- cbind(bray_curtis_pcoa_df_all,
                                       SPPID = FD_pathmeta$SPPID,
                                       PLNTFAM = FD_pathmeta$PLNTFAM)
ggplot(data = bray_curtis_pcoa_df_all_wmeta, aes(x=pcoa1, y=pcoa2, color=PLNTFAM)) + geom_point(aes(size=10)) +
  labs(x = "PC1",
       y = "PC2", 
       title = "Pathogen communities between plant species") +
  theme(title = element_text(size = 10))

# look at whole community dissimilarity across plots
# 1-390 all plots, individual species per plot
FD_pathOTU <- FD_path[,-c(390:442)]
FD_pathOTUmono <- FD_pathOTU[,c(6,16,35,40,51,52,67,75,86,90,99,142,154,173,198,201,212,223,235,256,263,273,285,287,324,352,356,365,368,389)]
write.csv(FD_pathOTUmono, "FD_path_mono.csv")
# average otu reads and round up

# bring back in, do BC dissimilarity
# predict against complementarity
allmono <- read.csv("allFD_mono.csv", head=T)
rownames(allmono) <- allmono$SPPID
allmono$SPPID <- NULL
allmonot <- t(allmono)
raremax <- min(rowSums(allmonot))
allmono_no0 <- allmonot[rowSums(allmonot[, -1])>0, ]

allmonoBC <- vegdist(allmono_no0, method="bray")
write.csv(as.matrix(allmonoBC), "FD-allmono-BC.csv")

avgmono <- read.csv("avg_all_mono_FD.csv", head=T)
rownames(avgmono) <- avgmono$SPPID
avgmono$SPPID <- NULL
avgmonot <- t(avgmono)
raremax <- min(rowSums(avgmonot))
avgmono_no0 <- avgmonot[rowSums(avgmonot[, -1])>0, ]

avgmonoBC <- vegdist(avgmono_no0, method="bray")
write.csv(as.matrix(avgmonoBC), "avg_all_mono_FD-BC.csv")

mono_wendo <- read.csv("AVG_ALL_MONO_WENDO.csv", head=T)
rownames(mono_wendo) <- mono_wendo$SPPID
mono_wendo$SPPID <- NULL
mono_wendot <- t(mono_wendo)
raremax <- min(rowSums(mono_wendot))
mono_wendo_no0 <- mono_wendot[rowSums(mono_wendot[, -1])>0, ]

mono_wendoBC <- vegdist(mono_wendo_no0, method="bray")
write.csv(as.matrix(mono_wendoBC), "all_mono_FD_wendo-BC.csv")

allfungmono <- read.csv("allfung_mono.csv", head=T)
rownames(allfungmono) <- allfungmono$SPPID
allfungmono$SPPID <- NULL
allfungmonot <- t(allfungmono)
raremax <- min(rowSums(allfungmonot))
allfungmono_no0 <- allfungmonot[rowSums(allfungmonot[, -1])>0, ]

allfungmonoBC <- vegdist(allfungmono_no0, method="bray")
write.csv(as.matrix(allfungmonoBC), "allfung_mono-BC.csv")

# subset out monocultures, dissimilarity for both total fungi & pathogens
str(FD_otus) # 1-390 all plots, 438-456 fungaltraits
all_otus <- FD_otus[, c(1:390)]
# rownames(all_otus) <- all_otus$OTU_ID
# all_otus$OTU_ID <- NULL
tall_otus <- t(all_otus)
colnames(tall_otus) <- tall_otus$OTU_ID

str(FD_meta)
all_meta <- FD_meta[c(1:390),]

all_meta$OTU_ID <- all_meta$unique_id
all_merged <- merge(all_meta, tall_otus, by="OTU_ID")

# weighted dissimilarity * proportion of amplicons that are pathogens ??
# diversity effect for individual species
# include realized proportion of species per plot


# look at dissimilarity between monocultures
# 403-419 pooled monocultures # diseased 
# look for candidate taxonomic groups/ species
# list all pathogens
FD_pathgen <- FD_path[,-c(1:393)]
# LOOK FOR ALTERNARIA
alternaria_mono <- FD_pathgen[FD_pathgen$Genus=="Alternaria",]
FD_pathmetamono$alternaria_mono <- t(alternaria_mono[,-c(6,17,20,25,28,30:49)])
summary(lm(alternaria_mono ~ SPPNO + PLNTFAM:SPPID, FD_pathmetamono))
ggplot(FD_pathmetamono, aes(x=PLNTFAM, y=alternaria_mono)) + geom_boxplot()


# DISSIMILARITY# DISSIMILARITYgeom_pointrange()
FD_pathmono <- FD_path[,-c(1:392,424:442)]
rownames(FD_pathmono) <- FD_pathmono$OTU_ID
FD_pathmono$OTU_ID <- NULL
FD_pathOTU_no0 <- FD_pathmono[rowSums(FD_pathmono[, -1])>0, ]
FD_pathmonot <- t(FD_pathmono)
raremax <- min(rowSums(FD_pathmonot))
FD_pathmono_no0 <- FD_pathmonot[rowSums(FD_pathmonot[, -1])>0, ]
FD_pathOTU_0 <- FD_pathmonot[rowSums(FD_pathmonot[, -1])<1, ]
list(rownames(FD_pathOTU_0))

FD_pathBC <- vegdist(FD_pathmono_no0, method="bray")
FD_pathmetamono <- read.csv("FD_metadata_mono.csv")
adonis2(FD_pathBC ~ PLNTFAM + SPPID:PLNTFAM, FD_pathmetamono)
anova(betadisper(FD_pathBC, FD_pathmetamono$SPPID))

bray_curtis_pcoa <- ecodist::pco(FD_pathBC)
bray_curtis_pcoa_df <- data.frame(pcoa1 = bray_curtis_pcoa$vectors[,1], 
                                  pcoa2 = bray_curtis_pcoa$vectors[,2])
bray_curtis_pcoa_df_wmeta <- cbind(bray_curtis_pcoa_df,
                                   SPPID = FD_pathmetamono$SPPID,
                                   PLNTFAM = FD_pathmetamono$PLNTFAM)

bray_curtis_pcoa_df_wmeta$SPPID <- factor(bray_curtis_pcoa_df_wmeta$SPPID, levels=c("AMOCAN","CHAFAS", "DALCAN", "DALPUR", "DESCAN", "DESILL", "BOUGRA", "ELYCAN", "PANVIR", "SCHSCO", "CORTIN", "ECHPAL", "HELMOL", "LIAPYC", "SILINT"))

ggplot(data = bray_curtis_pcoa_df_wmeta, aes(x=pcoa1, y=pcoa2, color=SPPID)) + geom_point(aes(size=10)) +
  labs(x = "PC1",
       y = "PC2", 
       title = "Monoculture pathogen communities") +
  theme(title = element_text(size = 10))

# plot pc1 as a response to sppid
summary(lm(pcoa1 ~ SPPID*PLNTFAM, bray_curtis_pcoa_df_wmeta))
ggplot(bray_curtis_pcoa_df_wmeta, aes(x=pcoa1, y=SPPID, color=pcoa1)) + geom_point()

# dilution = matrix for mono * 
# for each plot, calculate difference between monoculture - that species in mixture / SPPNO , sum these quantities for each species

# null ----
# PR calculation re-tries
# average DI per species per plot
plot_avg <- DI_123 %>%
  group_by(Plot, Species, Year) %>%
  summarise(avg_DI_plot = mean(DI_1, na.rm = TRUE), .groups = "drop")

# join and calculate difference
delta <- plot_avg %>%
  left_join(mono_avg, by = c("Species","Year")) %>%
  mutate(delta_DI = avg_DI_mono - avg_DI_plot)

# ok, now for each Species, calculate avg_DI (when SpRich=1) - avg_DI (when SpRich >1)
#species_refs <- plot_avg %>%
#  mutate(group = ifelse(SpRich == 1, "mono", "mix")) %>%
#  group_by(Species, group) %>%
#  summarise(ref_avg = mean(avg_DI), .groups = "drop") %>%
#  tidyr::pivot_wider(names_from = group, values_from = ref_avg)

#delta_all <- plot_avg %>%
#  left_join(species_refs, by = "Species") %>%
#  mutate(delta_DI = ifelse(is.na(mono - mix), 0, mono - mix))

# plot PR = Sum( pi *ri)
# where ri = (monoculture average disease incidence for species i) – (disease incidence of species i in that plot)
# pi = proportion of that plant in that plot

head(delta)
delta_all <- delta %>%
  rename(PLOTNO=Plot) %>%
  mutate(SPPID=Species)

combdat <- left_join(plantprop, delta_all, by=c("Year","PLOTNO","SPPID"))
head(combdat)
combdat$Year <- as.character(combdat$Year)

PR_df <- combdat %>%
  group_by(PLOTNO, Year) %>%
  mutate(
    padj = sum(PROPORTION[avg_DI_plot > 0], na.rm = TRUE),
    PR = ifelse(padj > 0,
                   sum(PROPORTION * delta_DI, na.rm = TRUE) / padj, 0)
  ) %>%
  ungroup()

PR_long <- Dilutioncorr %>%
  pivot_longer(
    cols = starts_with("PR_"), # all CE columns
    names_to = "Year", # new column for year
    names_prefix = "PR_", # remove "CE_" from names
    values_to = "PR" # new column for values
  )

# meta analysis
setwd("C:/Users/haley/OneDrive - University of Kansas/DI")
metafor_dat <- read.csv("metafor_dat.csv")
head(metafor_dat)

# Meta-Analysis via Multivariate/Multilevel Linear (Mixed-Effects) Models
# Full dataset is mycmetaspec
fit <- rma.mv(ln.phylo., V=VAR, mods = ~ factor(precip), random = list( ~ 1|factor(Species), 1|factor(Species:precip)), method = "REML", intercept = FALSE, data=metafor_dat)
summary(fit)
str(fit)
?rma.mv
# phylo stronger in low precip

printreg(fit, caption="Meta-Analysis via Multivariate/Multilevel Linear (Mixed-Effects) Models")
cat(print(anova(fit)), "Wald-type test of all the model coefficients")
refgrid.fit <- qdrg(object = fit, data = mycmetaspec)

# Estimated Marginal Means
emm.fit <- emmeans(refgrid.fit, ~ LifeHist)

# Contrasts, still not fully sure what im doing here.
pwpp(regrid(emm.fit), ylab = "Life History", sort = FALSE, values = FALSE) + geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey") +  scale_y_discrete(labels = c("nn" = "Non-Native", "early" = "Early", "late" = "Late")) + scale_color_manual(values = c("#1b9e77", "#d95f02", "#7570b3"))

print("Maginal Means")
emm.fit |> as_tibble() |> kable()

print("Contrast of Each Level Against Average of All Levels")
contrast(regrid(emm.fit), method = "eff") |> as_tibble() |> kable()

print("Pairwise Contrasts")
contrast(regrid(emm.fit), method = "pairwise") |> as_tibble() |> kable()

# Estimated Marginal Means
emm.fit <- emmeans(refgrid.fit, ~ plant_group)

# Contrasts, still not fully sure what im doing here.
pwpp(regrid(emm.fit), ylab = "plant_group", sort = FALSE, values = FALSE) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey") +
  scale_color_manual(
    values = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
  )

print("Maginal Means")
emm.fit |> as_tibble() |> kable()

print("Contrast of Each Level Against Average of All Levels")
contrast(regrid(emm.fit), method = "eff") |> as_tibble() |> kable()

print("Pairwise Contrasts")
contrast(regrid(emm.fit), method = "pairwise") |> as_tibble() |> kable()

# Estimated Marginal Means
emm.fit <- emmeans(refgrid.fit, ~ LifeHist * IsolateCode)

# Contrasts, still not fully sure what im doing here.
pwpp(regrid(emm.fit),
     by = "IsolateCode", rows = "IsolateCode", ylab = "Life History",
     values = FALSE, sort = FALSE,
     aes = list(
       label = list(size = rel(2.5), label.padding = unit(0.15, "lines"))
     )
) +
  scale_color_manual(
    values = c("#1b9e77", "#d95f02", "#7570b3")
  ) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey") +
  scale_y_discrete(
    labels = c("nn" = "Non-Native", "early" = "Early", "late" = "Late")
  ) +
  facet_grid("IsolateCode", labeller = as_labeller(isolate_names)) +
  theme(
    strip.text.y = element_text(angle = 0), aspect.ratio = 0.3,
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1,
                               size = rel(0.75)
    )
  )

print("Maginal Means")
emm.fit |> as_tibble() |> kable()

print("Contrast of Each Level Against Average of All Levels")
contrast(regrid(emm.fit), method = "eff", by = "IsolateCode") |> as_tibble() |> kable()
contrast(regrid(emm.fit), method = "eff", by = "LifeHist") |> as_tibble() |> kable()

print("Pairwise Contrasts")
contrast(regrid(emm.fit), method = "pairwise", by = "IsolateCode") |> as_tibble() |> kable()

# Estimated Marginal Means
emm.fit <- emmeans(refgrid.fit, ~ plant_group * IsolateCode)

# Contrasts, still not fully sure what im doing here.
pwpp(emm.fit,
     by = "IsolateCode", rows = "IsolateCode", ylab = "Plant group",
     values = FALSE, sort = FALSE,
     aes = list(label = list(size = rel(2.5), label.padding = unit(0.15, "lines")))
) +
  scale_color_manual(
    values = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
  ) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey") +
  facet_grid("IsolateCode", labeller = as_labeller(isolate_names)) +
  theme(
    strip.text.y = element_text(angle = 0), aspect.ratio = 0.3,
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1,
                               size = rel(0.75)
    )
  )

print("Maginal Means")
emm.fit |> as_tibble() |> kable()

print("Contrast of Each Level Against Average of All Levels")
contrast(regrid(emm.fit), method = "eff", by = "IsolateCode") |> as_tibble() |> kable()
contrast(regrid(emm.fit), method = "eff", by = "plant_group") |> as_tibble() |> kable()

print("Pairwise Contrasts")
contrast(regrid(emm.fit), method = "pairwise", by = "IsolateCode") |> as_tibble() |> kable()
contrast(regrid(emm.fit), method = "pairwise", by = "plant_group") |> as_tibble() |> kable()


# interaction fig
# LIAPYC
#model2_LIAP <- ggplot(liapyc2022, aes(x=SpRich, y=DI_1, color=Precip, fill=Precip)) + geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("skyblue","red")) + scale_fill_manual(values=c("skyblue","red")) +   labs(title="LIAPYC", x="Plant Species Richness", y = "Disease Incidence")+ theme(legend.position = 'top')
#ggsave(filename="LIAPYC2022.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# EUPALT
int_EUPA <- ggplot(eup2022, aes(x=SpRich, y=DI_1, color=PhyloFam, fill=PhyloFam)) + geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("magenta","black")) + scale_fill_manual(values=c("magenta","black")) +  labs(title="EUPALT", x="Plant Species Richness", y = "Disease Incidence")+ theme(legend.position = 'top')
#ggsave(filename="EUPALT2022.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# SILINT
in_SIL <- emmeans(model_sil, specs=~PhyloFam:Precip) %>% as.data.frame() %>%  ggplot(.,aes(x=factor(PhyloFam, level=c('Aster','Multi_fam')),color=Precip,y=emmean))+ scale_color_manual(values=c('skyblue','red')) +  geom_point()+  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))+  labs(title="SILINT", x="Plant family mix", y = "Mean disease incidence") + theme(legend.position = 'top')

# DALCAN
int_DALC <- ggplot(dalc2022, aes(x=SpRich, y=DI_1, color=PhyloFam, fill=PhyloFam)) + geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("darkorchid4","black")) + scale_fill_manual(values=c("darkorchid4","black")) +  labs(title="DALCAN", x="Plant Species Richness", y = "Disease Incidence")+ theme(legend.position = 'top')

int2_DALC <- emmeans(model_DALC, specs=~PhyloFam:Precip) %>% as.data.frame() %>%  ggplot(.,aes(x=factor(PhyloFam, level=c('Fab','Multi_fam')),color=Precip,y=emmean))+ scale_color_manual(values=c('skyblue','red')) +  geom_point()+  geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))+  labs(title="DALCAN", x="Plant family mix", y = "Mean disease incidence") + theme(legend.position = 'top')
#ggsave(filename="DALC.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

#SCHSCO
int_SCHS <- emmeans(model_sch, specs=~PhyloFam:Precip) %>% as.data.frame() %>% ggplot(.,aes(x=factor(PhyloFam, level=c('Poa','Multi_fam')),color=Precip,y=emmean))+ scale_color_manual(values=c('skyblue','red')) + geom_point()+ geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))+  labs(title="SCHSCO", x="Plant family mix", y = "Mean disease incidence") + theme(legend.position = 'top')
#ggsave(filename="SCHOFandPRe.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# ELYCAN
#model2_ELYC <- ggplot(ely2022, aes(x=SpRich, y=DI_1, color=Precip, fill=Precip)) + geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("skyblue","red")) + scale_fill_manual(values=c("skyblue","red")) + labs(title="ELYCAN", x="Plant Species Richness", y = "Disease Incidence") + theme(legend.position = 'top')
#ggsave(filename="ELYCAN2022.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

#model3_ELYC <- emmeans(model2_ely, specs=~PhyloFam:Precip) %>% as.data.frame() %>% ggplot(.,aes(x=factor(PhyloFam, level=c('Poa','Multi_fam')),color=Precip,y=emmean))+ geom_point()+scale_color_manual(values=c("skyblue","red")) + geom_errorbar(aes(ymin=lower.CL,ymax=upper.CL))+  labs(title="ELYCAN", x="Phylogenetic Dispersion", y = "Mean disease incidence") + theme(legend.position = 'top')
#ggsave(filename="ELYPFandPRe.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

#model4_ELYC <- ggplot(ely2022, aes(x=SpRich, y=DI_1, color=PhyloFam, fill=PhyloFam)) + geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("black","darkgreen"))+ scale_fill_manual(values=c("black","darkgreen")) + labs(title="ELYCAN", x="Plant Species Richness", y = "Disease Incidence") + theme(legend.position="top")
#ggsave(filename="model42022.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# DESCAN
int_DESC <- ggplot(desc2022, aes(x=SpRich, y=DI_1, color=PhyloFam, fill=PhyloFam))  +   geom_smooth(method=lm, level=0.95) + theme_classic() + scale_color_manual(values=c("darkorchid4","black")) + scale_fill_manual(values=c("darkorchid4","black"))  + labs(title="DESCAN", x="Plant Species Richness", y = "Disease Incidence")+ theme(legend.position = 'top')
#ggsave(filename="DESCAN2022.png", path = NULL, scale = 1.5, width = 5, height = 3, units ="in", dpi = 300, limitsize = TRUE)

# arrange and save whole fig

int_EUPA
in_SIL
int_SCHS
int_DALC
int2_DALC
int_DESC

theme_set(theme_pubr())
intfig <- grid.arrange(int2_DALC, in_SIL, int_SCHS, int_EUPA, int_DALC, int_DESC, ncol=3, nrow=2)
ggsave(intfig, filename = "intfig.png", path = NULL, scale=1, width=10, height=6, units="in", dpi=300, limitsize=TRUE)


## past calculations
# both years
# raw slope
ggplot(Dilutioncorr, aes(x=DIL_m21.22, y=CE)) + geom_smooth(method=glm)+
  labs(title="Foliar Disease Incidence Dilution 2021-22", x="Disease Dilution Slope", y = "Complementarity") # avg dilution decreases with increased complementarity
cor.test(Dilutioncorr$CE, Dilutioncorr$DIL_m21.22) # p <<< 0.001, cor -0.383 

# using slope and intercept per plant species, avg projected disease incidence per plot
cor1 <- ggplot(Dilutioncorr, aes(x=pred_DI21.22, y=CE)) + geom_smooth(method=glm)+
  labs(x="Predicted Avg Disease Incidence", y = "Complementarity") # avg dilution decreases with increased complementarity
cor.test(Dilutioncorr$CE, Dilutioncorr$pred_DI21.22) # p 0.089, cor -0.11

# avg slopes times plant species richness
cor2 <- ggplot(Dilutioncorr, aes(x=m_avgXpsr21.22, y=CE)) + geom_smooth(method=glm)+
  labs(x="Avg Dilution X Plnt Sp Rich", y = "Complementarity") # avg dilution decreases with increased complementarity
cor.test(Dilutioncorr$CE, Dilutioncorr$m_avgXpsr21.22) # p 0.001, cor -0.21

# just 2021 NS
# using slope and intercept per plant species, avg projected disease incidence per plot
cor3 <- ggplot(Dilutioncorr, aes(x=pred_DI21, y=CE)) + geom_smooth(method=glm)+
  labs(x="Predicted Avg Disease Incidence", y = "Complementarity") # avg dilution decreases with increased complementarity
cor.test(Dilutioncorr$CE, Dilutioncorr$pred_DI21) # NS

dilutionfig <- ggarrange(cor1, cor2, ncol=2, nrow=1)
dilutionfig2 <- annotate_figure(dilutionfig, top = text_grob("Dilution - Complementarity Correlation", face = "bold", size = 14))
ggsave(dilutionfig2, filename="Dilutionfig.jpeg", path="C:/Users/haley/OneDrive - University of Kansas/DI/figures", scale=1, width=10, height=4, limitsize=T)

# avg slopes times plant species richness
ggplot(Dilutioncorr, aes(x=m_avgXspr21, y=CE)) + geom_smooth(method=glm)+
  labs(title="Average dilution by sp richness 2021", x="Avg Dilution X Plnt Sp Rich", y = "Complementarity") # avg dilution decreases with increased complementarity
cor.test(Dilutioncorr$CE, Dilutioncorr$m_avgXspr21) # NS
