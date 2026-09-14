# Testing Lasso Regression Function
# CEW
# 17 Dec 2025

if (!require("pacman")) install.packages("pacman")
pacman::p_load(dplyr, tidyr, readxl, stringr, readr, glmnet, ISLR, ggpubr, gt, gtExtras, scales)
source('get_Lasso_CVM.R')
source('get_Lasso_coef_CI.R')
source('get_Lasso_coefs.R')
source('APSLassoFunction.R')
source('run_Lasso.R')



Fh <- read_delim('./APS/sample3_Fh_PDF.gr', skip = 25) %>% 
  dplyr::rename('Fh' = 'Gr')
amSi <- read_delim('./APS/sample6_amSi_PDF.gr', skip = 25) %>% 
  dplyr::rename('amSi' = 'Gr')
Gt <- read_delim('./APS/sample4_Gt_PDF.gr', skip = 25) %>% 
  dplyr::rename('Gt' = 'Gr')
Lp <- read_delim('./APS/sample5_Lp_PDF.gr', skip = 25) %>% 
  dplyr::rename('Lp' = 'Gr')
Kt <- read_delim('./APS/sample7_Kt_PDF.gr', skip = 25) %>% 
  dplyr::rename('Kt' = 'Gr')
Br <- read_delim('./APS/Birnessite_calc.cgr', skip = 8) %>% 
  dplyr::rename('Br' = 'Gr') %>% 
  mutate(Br = Br/(0.5*r)) #scale Br because it's a calculated structure
Mt <- read_delim('./APS/Magnetite_calc_Qdamp0.1.cgr', skip = 8) %>% 
  dplyr::rename('Mt' = 'Gr') %>% 
  mutate(Mt = Mt/(0.5*r))


Components1 <- full_join(Fh, amSi, by = 'r') %>%
  full_join(Gt, by = 'r') %>% 
  full_join(Lp, by = 'r') %>% 
  full_join(Kt, by = 'r') %>%
  full_join(Br, by = 'r') %>% 
  full_join(Mt, by = 'r') %>%
  # multiply by relative mass attenuation coefficient
  mutate(Fh = Fh * 1,
         amSi = amSi * 3.32,
         Gt = Gt * 1,
         Lp = Lp * 1,
         Kt = Kt * 3.49,
         Br = Br * 1.12,
         Mt = Mt * 0.897)


data_dir <- './PDF Data/2023_2024'

metadata <- read_csv('./APS/SampleKey.csv') %>% 
  separate_wider_delim(cols = Reservoir_Date, delim = '_', names = c('Reservoir', 'Date')) %>% 
  mutate(Date = as.Date(Date),
         Reservoir = as.factor(Reservoir),
         Year = as.factor(Year)) %>% 
  rename('Sample' = 'ID')

#ts_fullr <- run_lasso(data_dir = data_dir, rLim1 = 0.75, rLim2 = 30, 
#                         components = Components1)

#ts_fullr_metadata <- ts_fullr %>%  
#  left_join(metadata) %>%
#  na.omit() %>% 
#  arrange(Date) %>% 
#  mutate(ID = factor(ID, levels = c('amSi', 'Kt', 'Br', 'Mt', 'Lp', 'Gt', 'Fh')))

# LpGtSum <- ts_fullr_metadata %>% 
#   filter(ID == 'Lp' | ID == 'Gt') %>% 
#   group_by(Sample, Reservoir, Date, Year) %>% 
#   summarise(LpGtSum = sum(mean, na.rm = TRUE),
#             LpGtCI_low = sum(lower, na.rm = TRUE),
#             LpGtCI_up = sum(upper, na.rm = TRUE)) %>% 
#   ungroup() %>% 
#   na.omit()



mycolors <- c("gray90", "gray70", "#00B6EB", "#00C094", "#53B400", "#C49A00", "#F8766D")
mycolors2 <- c("#00B6EB", "#00C094", "#53B400", "#C49A00", "#F8766D")



#twoPlot2 <- ggarrange(plot2a, plot4a, nrow = 1,
#                     common.legend = TRUE, legend = 'bottom')

metals <- read_csv("https://pasta.lternet.edu/package/data/eml/edi/455/9/9a072c4e4af39f96f60954fc4f7d8be5")

Fe_conc <- metals %>% 
  filter(DateTime >= as.Date('2024-01-01 00:00:00'),
         Site == 50,
         Reservoir == 'FCR' | Reservoir == 'BVR',
         Depth_m >= 6) %>% 
  select(Reservoir, Site, DateTime, Depth_m, TFe_mgL, SFe_mgL) %>% 
  mutate(FeDiff = TFe_mgL - SFe_mgL,
         Year = year(DateTime),
         Date = date(DateTime)) %>% 
  group_by(Reservoir, Year, Date) %>% 
  summarise(AvgTFe = mean(TFe_mgL, na.rm = TRUE),
            AvgSFe = mean(SFe_mgL, na.rm = TRUE),
            SFe_mM = AvgSFe/55.845) %>% 
  ungroup() %>% 
  group_by(Reservoir, Year) %>% 
  mutate(Duration_days = as.numeric(Date - lag(Date, n = 1)))

FCRFe <- Fe_conc %>% 
  filter(Reservoir == 'FCR')

BVRFe <- Fe_conc %>% 
  filter(Reservoir == 'BVR')

# RMSE <- ts_fullr_metadata %>% 
#   filter(Year == 2024, 
#          RMSE >= 0.05) %>% 
#   select(Date, Reservoir, Year) %>% 
#   mutate(y = 1.025) %>% 
#   distinct(Date, .keep_all = TRUE)





# # # # # # 



ts_15r <- run_lasso(data_dir = data_dir, rLim1 = 0.75, rLim2 = 15, 
                    components = Components1)

ts_15r_metadata <- ts_15r %>%  
  left_join(metadata) %>%
  na.omit() %>% 
  arrange(Date) %>% 
  mutate(ID = factor(ID, levels = c('amSi', 'Kt', 'Br', 'Mt', 'Lp', 'Gt', 'Fh')),
         r = 15) %>% 
  filter(Year == 2024)

FCR_RMSE <- ts_15r_metadata %>% 
  filter(Reservoir == 'FCR') %>%
  group_by(Reservoir, Date) %>% 
  summarise(RMSE = unique(RMSE)) %>% 
  ungroup() %>% 
  mutate(Date = as.character(Date),
         RMSE = round(RMSE, digits = 2)) %>% 
  pivot_wider(names_from = Date, values_from = RMSE) %>% 
  mutate(ID = 'RMSE')


coeff_table_clean_FCR <- ts_15r_metadata %>% 
  select(-c(Sample, r, Year)) %>%
  filter(Reservoir == 'FCR') %>%
  select(ID, lower, mean, upper, Reservoir, Date) %>%
  mutate(across('lower':'upper', ~round(.x, digits = 2)),
         ConInt95 = paste(lower, upper, sep = '-'),
         Mean_CI95 = paste(mean, ' (', ConInt95, ')', sep = '')) %>%
  select(Reservoir, Date, ID, Mean_CI95) %>% 
  pivot_wider(names_from = Date, values_from = Mean_CI95) %>% 
  rbind(FCR_RMSE) %>% 
  gt() %>% cols_align('center') %>%
  #gt_highlight_cols(columns = c('Reservoir', 'Date', 'mean'),
  #font_color = 'black', fill = 'gray60', alpha = 0) %>% 
  gt_theme_nytimes() %>% tab_options(table_body.hlines.color = 'gray60',
                                     table_body.vlines.color = 'gray60')

BVR_RMSE <- ts_15r_metadata %>% 
  filter(Reservoir == 'BVR') %>%
  group_by(Reservoir, Date) %>% 
  summarise(RMSE = unique(RMSE)) %>% 
  ungroup() %>% 
  mutate(Date = as.character(Date),
         RMSE = round(RMSE, digits = 3)) %>% 
  pivot_wider(names_from = Date, values_from = RMSE) %>% 
  mutate(ID = 'RMSE')

coeff_table_clean_BVR <- ts_15r_metadata %>% 
  select(-c(Sample, r, Year)) %>%
  filter(Reservoir == 'BVR') %>%
  select(ID, lower, mean, upper, Reservoir, Date) %>%
  mutate(across('lower':'upper', ~round(.x, digits = 2)),
         ConInt95 = paste(lower, upper, sep = '-'),
         Mean_CI95 = paste(mean, ' (', ConInt95, ')', sep = '')) %>%
  select(Reservoir, Date, ID, Mean_CI95) %>% 
  pivot_wider(names_from = Date, values_from = Mean_CI95) %>% 
  rbind(BVR_RMSE) %>% 
  gt() %>% cols_align('center') %>%
  #gt_highlight_cols(columns = c('Reservoir', 'Date', 'mean'),
  #font_color = 'black', fill = 'gray60', alpha = 0) %>% 
  gt_theme_nytimes() %>% tab_options(table_body.hlines.color = 'gray60',
                                     table_body.vlines.color = 'gray60')


coeff_table_smol_FCR <- ts_15r_metadata %>% 
  select(-c(Sample, r, Year)) %>%
  filter(Reservoir == 'FCR') %>%
  select(ID, mean, Reservoir, Date) %>%
  mutate(Proportion = round(mean, digits = 2)) %>%
  select(Reservoir, Date, ID, Proportion) %>% 
  pivot_wider(names_from = Date, values_from = Proportion) %>%
  arrange(desc(ID)) %>% 
  rbind(FCR_RMSE) %>%
  #mutate(ID = factor(ID, levels = c('Fh', 'Gt', 'Lp', 'Mt', 'Br', 'amSi', 'Kt', 'RMSE'))) %>% 
  gt() %>% cols_align('center') %>%
  #gt_highlight_cols(columns = c('Reservoir', 'Date', 'mean'),
  #font_color = 'black', fill = 'gray60', alpha = 0) %>% 
  gt_theme_nytimes() %>% tab_options(table_body.hlines.color = 'gray60',
                                     table_body.vlines.color = 'gray60')
#make same plot but with mg/kg Fe and Mn

coeff_table_smol_BVR <- ts_15r_metadata %>% 
  select(-c(Sample, r, Year)) %>%
  filter(Reservoir == 'BVR') %>%
  select(ID, mean, Reservoir, Date) %>%
  mutate(Proportion = round(mean, digits = 2)) %>%
  select(Reservoir, Date, ID, Proportion) %>% 
  pivot_wider(names_from = Date, values_from = Proportion) %>%
  arrange(desc(ID)) %>% 
  rbind(BVR_RMSE) %>%
  #mutate(ID = factor(ID, levels = c('Fh', 'Gt', 'Lp', 'Mt', 'Br', 'amSi', 'Kt', 'RMSE'))) %>% 
  gt() %>% cols_align('center') %>%
  #gt_highlight_cols(columns = c('Reservoir', 'Date', 'mean'),
  #font_color = 'black', fill = 'gray60', alpha = 0) %>% 
  gt_theme_nytimes() %>% tab_options(table_body.hlines.color = 'gray60',
                                     table_body.vlines.color = 'gray60')



CN_metals_raw <- read_csv('CN_Metals_Flux_2018_2024.csv')

metals2 <- CN_metals_raw %>% 
  select(Date, Reservoir, Depth_m, Duration_days,
         CombinedFilterVol_L, CombinedCollectionVol_L,
         CombinedSedMass_g, TFe_g, TFeFlux_gm2d,
         TMn_g, TMnFlux_gm2d, TAl_g, TAlFlux_gm2d,
         TOC_g, TOCFlux_gm2d) %>%
  filter(year(Date) >= 2024,
         Depth_m == 8) %>%
  mutate(TotalSed_g = (CombinedCollectionVol_L/CombinedFilterVol_L)*CombinedSedMass_g,
         Fh_gL = (TFe_g * 1.809)/CombinedCollectionVol_L, # conversion from Hiemstra 2019, 101g of Fh per mol of Fe
         FeSedRatio = TFe_g/TotalSed_g,
         MnSedRatio = TMn_g/TotalSed_g,
         AlSedRatio = TAl_g/TotalSed_g,
         TOCSedRatio = TOC_g/TotalSed_g) %>% 
  group_by(Reservoir, Date, Duration_days) %>%
  summarise(AvgSed_g = mean(TotalSed_g, na.rm = TRUE),
            AvgFe_g = mean(TFe_g, na.rm = TRUE),
            AvgMn_g = mean(TMn_g, na.rm = TRUE),
            AvgAl_g = mean(TAl_g, na.rm = TRUE),
            AvgTOC_g = mean(TOC_g, na.rm = TRUE),
            AvgFh_gL = mean(Fh_gL, na.rm = TRUE),
            AvgFeSedRatio = mean(FeSedRatio, na.rm = TRUE),
            AvgMnSedRatio = mean(MnSedRatio, na.rm = TRUE),
            AvgAlSedRatio = mean(AlSedRatio, na.rm = TRUE),
            AvgTOCSedRatio = mean(TOCSedRatio, na.rm = TRUE)) %>% 
  ungroup() %>% 
  mutate(RatioSum = AvgFeSedRatio + AvgMnSedRatio + AvgAlSedRatio + AvgTOCSedRatio)

metals2_long <- metals2 %>% 
  select(Reservoir, Date, AvgFeSedRatio, AvgMnSedRatio,
         AvgAlSedRatio, AvgTOCSedRatio) %>% 
  pivot_longer(cols = AvgFeSedRatio:AvgTOCSedRatio, 
               names_to = 'Element', values_to = 'Proportion') %>% 
  mutate(Year = year(Date),
         Element = factor(Element, levels = c('AvgAlSedRatio', 'AvgMnSedRatio', 'AvgFeSedRatio', 'AvgTOCSedRatio'),
                          labels = c('Al', 'Mn', 'Fe', 'TOC')))

SedMol <- metals2 %>% 
  select(Reservoir, Date, AvgFe_g, AvgMn_g,
         AvgAl_g, AvgTOC_g) %>%
  mutate(Fe = AvgFe_g/55.845,
         Mn = AvgMn_g/54.938,
         Al = AvgAl_g/26.982,
         C = (AvgTOC_g*0.5244)/12.011,
         CFe = C/Fe,
         MnFe = Mn/Fe,
         AlFe = Al/Fe) #%>% 
#select(Reservoir, Date, CFe, MnFe, AlFe) %>% 
#pivot_longer(cols = CFe:AlFe, names_to = 'Species',
#values_to = 'Ratio')

FhRates <- metals2 %>% 
  select(Date, Reservoir, Duration_days, AvgFh_gL) %>%
  rename('SedDuration_days' = 'Duration_days') %>% 
  mutate(TrapStart = Date - SedDuration_days,
         Fh_gLd = AvgFh_gL/SedDuration_days) %>% 
  select(TrapStart, Date, Reservoir, Fh_gLd)


SedFeConc <- metals2 %>% 
  select(Date, Reservoir, Duration_days, AvgSed_g, AvgFeSedRatio, AvgFh_gL) %>%
  rename('SedDuration_days' = 'Duration_days') %>%
  mutate(TrapEnd = Date) %>% 
  full_join(Fe_conc) %>% 
  arrange(Date)




FeFh <- SedFeConc %>%
  mutate(TrapStart = Date - SedDuration_days,
         Fh_gLd = round(AvgFh_gL/SedDuration_days, digits = 5)) %>% 
  select(TrapStart, TrapEnd, Date, Reservoir, Duration_days, SedDuration_days, AvgFh_gL, SFe_mM, Fh_gLd) %>% 
  arrange(Date) %>% 
  mutate(AvgFh_gL = if_else(between(Date, as.Date('2024-04-02'), as.Date('2024-04-14')) & Reservoir == 'FCR',
                            0.00108*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-04-02'), as.Date('2024-04-14')) & Reservoir == 'BVR',
                            0.00152*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-04-16'), as.Date('2024-04-28')) & Reservoir == 'BVR',
                            0.00172*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-04-16'), as.Date('2024-04-28')) & Reservoir == 'FCR',
                            0.00136*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-04-30'), as.Date('2024-05-12')) & Reservoir == 'BVR',
                            0.00178*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-04-30'), as.Date('2024-05-12')) & Reservoir == 'FCR',
                            0.00199*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-05-14'), as.Date('2024-05-26')) & Reservoir == 'BVR',
                            0.00160*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-05-14'), as.Date('2024-05-26')) & Reservoir == 'FCR',
                            0.00280*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-05-28'), as.Date('2024-06-09')) & Reservoir == 'BVR',
                            0.00110*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-05-28'), as.Date('2024-06-09')) & Reservoir == 'FCR',
                            0.00319*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-06-11'), as.Date('2024-06-23')) & Reservoir == 'BVR',
                            0.00079*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-06-11'), as.Date('2024-06-23')) & Reservoir == 'FCR',
                            0.00264*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-06-25'), as.Date('2024-07-07')) & Reservoir == 'BVR',
                            0.00284*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-06-25'), as.Date('2024-07-07')) & Reservoir == 'FCR',
                            0.00324*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-07-09'), as.Date('2024-07-21')) & Reservoir == 'BVR',
                            0.00272*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-07-09'), as.Date('2024-07-21')) & Reservoir == 'FCR',
                            0.00537*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-07-23'), as.Date('2024-08-04')) & Reservoir == 'BVR',
                            0.00323*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-07-23'), as.Date('2024-08-04')) & Reservoir == 'FCR',
                            0.00488*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-08-06'), as.Date('2024-08-18')) & Reservoir == 'BVR',
                            0.00542*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-08-06'), as.Date('2024-08-18')) & Reservoir == 'FCR',
                            0.00480*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-08-20'), as.Date('2024-09-01')) & Reservoir == 'BVR',
                            0.00421*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-08-20'), as.Date('2024-09-01')) & Reservoir == 'FCR',
                            0.00568*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-09-03'), as.Date('2024-09-16')) & Reservoir == 'FCR',
                            0.00982*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-09-03'), as.Date('2024-09-22')) & Reservoir == 'BVR',
                            0.00362*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-09-18'), as.Date('2024-09-30')) & Reservoir == 'FCR',
                            0.00617*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-09-24'), as.Date('2024-10-06')) & Reservoir == 'BVR',
                            0.00434*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-10-02'), as.Date('2024-10-14')) & Reservoir == 'FCR',
                            0.00497*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-10-08'), as.Date('2024-10-20')) & Reservoir == 'BVR',
                            0.00622*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-10-16'), as.Date('2024-10-28')) & Reservoir == 'FCR',
                            0.00295*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-10-22'), as.Date('2024-11-03')) & Reservoir == 'BVR',
                            0.00531*Duration_days, AvgFh_gL),
         AvgFh_gL = if_else(between(Date, as.Date('2024-10-30'), as.Date('2024-11-18')) & Reservoir == 'FCR',
                            0.00472*Duration_days, AvgFh_gL)) %>% 
  select(Date, Reservoir, AvgFh_gL, SFe_mM) %>% 
  na.omit() %>% 
  mutate(Fe2Fh_mMgL = SFe_mM/AvgFh_gL)

Fe2FhRatio <- FeFh %>% 
  select(Date, Reservoir, Fe2Fh_mMgL) %>% 
  mutate(Fe2Fh_mMgL = round(Fe2Fh_mMgL, digits = 3)) %>% 
  pivot_wider(names_from = Reservoir, values_from = Fe2Fh_mMgL) %>% 
  arrange(Date) %>% 
  mutate(FCR_BVR = BVR/FCR)

FCRFeFh <- FeFh %>% 
  filter(Reservoir == 'FCR')

BVRFeFh <- FeFh %>% 
  filter(Reservoir == 'BVR')

ChemData <- read_csv("https://pasta.lternet.edu/package/data/eml/edi/199/13/3f09a3d23b7b5dd32ed7d28e9bc1b081")

Chem2024 <- ChemData %>% 
  filter(year(DateTime) == 2024,
         Reservoir == 'FCR' | Reservoir == 'BVR',
         Site == 50,
         Depth_m >= 6)

DOC2024 <- Chem2024 %>% 
  select(Reservoir, Site, DateTime, Depth_m, DOC_mgL) %>% 
  mutate(Date = date(DateTime)) %>% 
  group_by(Reservoir, Site, Date) %>% 
  summarise(AvgDOC_mgL = mean(DOC_mgL, na.rm = TRUE)) %>% 
  ungroup()

SSi <- metals %>% 
  filter(Reservoir == 'FCR' | Reservoir == 'BVR',
         Site == 50,
         Depth_m >= 6,
         year(DateTime) == 2024) %>% 
  mutate(Date = date(DateTime)) %>% 
  group_by(Reservoir, Site, Date) %>% 
  summarise(AvgSSi_mgL = mean(SSi_mgL, na.rm = TRUE)) %>% 
  ungroup()

WaterChem <- DOC2024 %>% 
  full_join(SSi) %>% 
  pivot_longer(cols = c(AvgDOC_mgL, AvgSSi_mgL),
               names_to = 'Species', values_to = 'Concentration_mgL') %>% 
  mutate(Species = factor(Species, levels = c('AvgDOC_mgL', 'AvgSSi_mgL'),
                          labels = c('DOC', 'Soluble Si')))


SiFeMol <- SedMol %>% 
  full_join(SSi) %>% 
  na.omit() %>% 
  mutate(SSi_gL = AvgSSi_mgL/1000,
         SSi_g = SSi_gL *1.8,
         SSi_mol = SSi_g/28.086,
         SiFe = SSi_mol/Fe)

LpGtSum <- ts_15r_metadata %>%
  filter(ID == 'Lp' | ID == 'Gt') %>%
  group_by(Sample, Reservoir, Date, Year) %>%
  summarise(LpGtSum = sum(mean, na.rm = TRUE),
            LpGtCI_low = sum(lower, na.rm = TRUE),
            LpGtCI_up = sum(upper, na.rm = TRUE)) %>%
  ungroup() %>%
  na.omit()


FhFullPlot1 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  ggtitle('FCR 2024') +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = mean, fill = ID), color = 'gray30', just = 1) +
  scale_fill_manual(values = mycolors) +
  scale_y_continuous(sec.axis = sec_axis(name = 'Fe(II)/Fh (mmol/g)', transform = ~.*20)) +
  geom_line(aes(Date, Fe2Fh_mMgL/20), color = 'black', data = FCRFeFh,
            linewidth = 1.1) +
  #geom_point(aes(Date-5, y), data = RMSE %>% filter(Reservoir == 'FCR'),
  #shape = '*', size = 3) +
  ylab('Proportion') +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  #ylab('Relative Percent of Fe-Bearing Minerals') +
  labs(fill = '') + xlab('')



FhFullPlot2 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_y_continuous(sec.axis = sec_axis(transform = ~. *20, name = 'Fe(II)/Fh (mmol/g)')) +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = mean, fill = ID), color = 'gray30', just = 1) +
  geom_line(aes(Date, Fe2Fh_mMgL/20), color = 'black', data = BVRFeFh,
            linewidth = 1.1) +
  scale_fill_manual(values = mycolors) +
  #geom_point(aes(Date-5, y), data = RMSE %>% filter(Reservoir == 'FCR'),
  #shape = '*', size = 3) +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  ylab('Proportion') +
  ggtitle('BVR 2024') + xlab('') +
  theme(legend.position = 'right') + labs(fill = '')



Fh15Plot1 <- ts_15r_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  ggtitle('FCR 2024') +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = mean, fill = ID), color = 'gray30', just = 1) +
  scale_fill_manual(values = mycolors) +
  scale_y_continuous(sec.axis = sec_axis(name = 'Fe(II)/Fh (mmol/g)', transform = ~.*20)) +
  geom_line(aes(Date, Fe2Fh_mMgL/20), color = 'black', data = FCRFeFh,
            linewidth = 1.1) +
  #geom_point(aes(Date-5, y), data = RMSE %>% filter(Reservoir == 'FCR'),
  #shape = '*', size = 3) +
  ylab('Proportion') +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  #ylab('Relative Percent of Fe-Bearing Minerals') +
  labs(fill = '') + xlab('')



Fh15Plot2 <- ts_15r_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_y_continuous(sec.axis = sec_axis(transform = ~. *20, name = 'Fe(II)/Fh (mmol/g)')) +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = mean, fill = ID), color = 'gray30', just = 1) +
  geom_line(aes(Date, Fe2Fh_mMgL/20), color = 'black', data = BVRFeFh,
            linewidth = 1.1) +
  scale_fill_manual(values = mycolors) +
  #geom_point(aes(Date-5, y), data = RMSE %>% filter(Reservoir == 'FCR'),
  #shape = '*', size = 3) +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  ylab('Proportion') +
  ggtitle('BVR 2024') + xlab('') +
  theme(legend.position = 'right') + labs(fill = '')



mycolors3 <- c("#53B400", "#C49A00", "#F8766D")
mycolors4 <- c("#53B400", "#C49A00", 'gray30')

SumAvg1 <- LpGtSum %>% 
  filter(Reservoir == 'FCR' & Year == 2024) %>% 
  summarise(AvgSum = mean(LpGtSum, na.rm = TRUE))


PropPlot1 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'Kt',
         ID != 'amSi',
         ID != 'Mt',
         ID != 'Fh',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  geom_hline(yintercept = SumAvg1$AvgSum, color = 'gray60', linetype = 2) +
  #geom_point(aes(Date, Coeffs, color = ID, shape = ID)) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID)) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
                  data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'FCR')) +
  geom_line(aes(Date, LpGtSum), color = 'gray20',
            data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'FCR')) +
  scale_color_manual(values = mycolors4) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 0.4)) + xlab('')

SumAvg2 <- LpGtSum %>% 
  filter(Reservoir == 'BVR' & Year == 2024) %>% 
  summarise(AvgSum = mean(LpGtSum, na.rm = TRUE))

PropPlot2 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'Kt',
         ID != 'amSi',
         ID != 'Mt',
         ID != 'Fh',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  geom_hline(yintercept = SumAvg2$AvgSum, color = 'gray60', linetype = 2) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID)) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
                  data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  geom_line(aes(Date, LpGtSum), color = 'gray20',
            data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  scale_color_manual(values = mycolors4) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 0.4)) +
  theme(legend.position = 'right') + xlab('')


LpGtSum15 <- ts_15r_metadata %>% 
  filter(ID == 'Lp' | ID == 'Gt') %>% 
  group_by(Sample, Reservoir, Date, Year) %>% 
  summarise(LpGtSum = sum(mean, na.rm = TRUE),
            LpGtCI_low = sum(lower, na.rm = TRUE),
            LpGtCI_up = sum(upper, na.rm = TRUE)) %>% 
  ungroup() %>% 
  na.omit()


SumAvgA <- LpGtSum15 %>% 
  filter(Reservoir == 'FCR' & Year == 2024) %>% 
  summarise(AvgSum = mean(LpGtSum, na.rm = TRUE))

PropPlot15A <- ts_15r_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'Kt',
         ID != 'amSi',
         ID != 'Mt',
         ID != 'Fh',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  geom_hline(yintercept = SumAvgA$AvgSum, color = 'gray60', linetype = 2) +
  #geom_point(aes(Date, Coeffs, color = ID, shape = ID)) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID),
                  size = 0.25) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
                  data = LpGtSum15 %>% filter(Year == 2024 & Reservoir == 'FCR'),
                  size = 0.25) +
  geom_line(aes(Date, LpGtSum), color = 'gray20',
            data = LpGtSum15 %>% filter(Year == 2024 & Reservoir == 'FCR')) +
  scale_color_manual(values = mycolors4) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 0.5)) + xlab('')


SumAvgB <- LpGtSum15 %>% 
  filter(Reservoir == 'BVR' & Year == 2024) %>% 
  summarise(AvgSum = mean(LpGtSum, na.rm = TRUE))

PropPlot15B <- ts_15r_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'Kt',
         ID != 'amSi',
         ID != 'Mt',
         ID != 'Fh',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  geom_hline(yintercept = SumAvgB$AvgSum, color = 'gray60', linetype = 2) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID),
                  size = 0.25) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
                  data = LpGtSum15 %>% filter(Year == 2024 & Reservoir == 'BVR'),
                  size = 0.25) +
  geom_line(aes(Date, LpGtSum), color = 'gray20',
            data = LpGtSum15 %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  scale_color_manual(values = mycolors4) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 0.5)) +
  theme(legend.position = 'right') + xlab('')



FeSedPlot1 <- metals2_long %>% 
  filter(Year == 2024 & Reservoir == 'FCR',
         Element != 'Mn',
         Element != 'Al',
         Element != 'TOC') %>% 
  ggplot() +
  scale_y_continuous(limits = c(0,50)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  geom_point(aes(x = Date, y = Proportion*100, color = Element, shape = Element)) +
  geom_line(aes(x = Date, y = Proportion*100, color = Element)) +
  ylab('Weight %') + xlab('')

FeSedPlot2 <- metals2_long %>% 
  filter(Year == 2024 & Reservoir == 'BVR',
         Element != 'Mn',
         Element != 'Al',
         Element != 'TOC') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_y_continuous(limits = c(0,50))+
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_point(aes(x = Date, y = Proportion*100, color = Element, shape = Element)) +
  geom_line(aes(x = Date, y = Proportion*100, color = Element)) +
  ylab('Weight %') + xlab('')


WCPlot1 <- WaterChem %>%
  na.omit() %>% 
  filter(Reservoir == 'FCR') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 10)) +
  geom_point(aes(Date, Concentration_mgL, color = Species, shape = Species)) + 
  geom_line(aes(Date, Concentration_mgL, color = Species)) +
  ylab('Concentration (mg/L)') + xlab('') + theme(legend.position = 'none')

WCPlot2 <- WaterChem %>%
  na.omit() %>% 
  filter(Reservoir == 'BVR') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  scale_y_continuous(limits = c(0, 10)) +
  geom_point(aes(Date, Concentration_mgL, color = Species, shape = Species)) + 
  geom_line(aes(Date, Concentration_mgL, color = Species)) +
  ylab('Concentration (mg/L)') + xlab('')


SedMolPlot1 <- SedMol %>% 
  filter(Reservoir == 'FCR') %>% 
  ggplot() +
  scale_y_continuous(limits = c(0,10)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  geom_point(aes(x = Date, y = Ratio, color = Species, shape = Species)) +
  geom_line(aes(x = Date, y = Ratio, color = Species)) +
  ylab('Molar Ratio') + xlab('')

SedMolPlot2 <- SedMol %>% 
  filter(Reservoir == 'BVR') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  scale_y_continuous(limits = c(0,20))+
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_point(aes(x = Date, y = Ratio, color = Species, shape = Species)) +
  geom_line(aes(x = Date, y = Ratio, color = Species)) +
  ylab('Molar Ratio') + xlab('')


Test1 <- metals2 %>%
  #filter(Reservoir == 'FCR') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  geom_point(aes(x = Date, y = AvgFh_gL*1.8, color = Reservoir)) +
  geom_line(aes(x = Date, y = AvgFh_gL*1.8, color = Reservoir))

Test2 <- metals2 %>%
  filter(Reservoir == 'BVR') %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  geom_point(aes(x = Date, y = AvgFh_gL*1.8)) +
  geom_line(aes(x = Date, y = AvgFh_gL*1.8))


metals3 <- CN_metals_raw %>% 
  select(Date, Reservoir, Depth_m, TFeFlux_gm2d) %>%
  filter(year(Date) >= 2024,
         Depth_m == 8) %>% 
  na.omit() %>% 
  group_by(Date, Reservoir, Depth_m) %>% 
  summarise(AvgTFeFlux_gm2d = mean(TFeFlux_gm2d, na.rm = TRUE)) %>% 
  ungroup()


Test2 <- metals3 %>%
  ggplot() +
  theme_bw(base_size = 12) +
  geom_point(aes(x = Date, y = AvgTFeFlux_gm2d, color = Reservoir)) +
  geom_line(aes(x = Date, y = AvgTFeFlux_gm2d, color = Reservoir))



ComboPlot1 <- ggarrange(FhFullPlot1, PropPlot1, FeSedPlot1,
                        nrow = 3, ncol = 1, align = 'v', heights = c(2,1,1),
                        labels = c('A', 'C', 'E')) 

ComboPlot2 <- ggarrange(FhFullPlot2, PropPlot2, FeSedPlot2,
                        nrow = 3, ncol = 1, align = 'v', heights = c(2,1,1),
                        labels = c('B', 'D', 'F'))

ComboPlot <- ggarrange(ComboPlot1, ComboPlot2, ncol = 2, widths = c(1,1.3))

ggsave(ComboPlot, height = 12, width = 10, units = 'in',
       filename = 'PDF_Combo_Fe.png')


ComboPlotA <- ggarrange(Fh15Plot1, PropPlot15A, FeSedPlot1,
                        nrow = 3, ncol = 1, align = 'v', heights = c(2,1,1),
                        labels = c('A', 'C', 'E')) 

ComboPlotB <- ggarrange(Fh15Plot2, PropPlot15B, FeSedPlot2,
                        nrow = 3, ncol = 1, align = 'v', heights = c(2,1,1),
                        labels = c('B', 'D', 'F'))

ComboPlotC <- ggarrange(ComboPlotA, ComboPlotB, ncol = 2, widths = c(1,1.3))

ggsave(ComboPlotC, height = 12, width = 10, units = 'in',
       filename = 'PDF_Combo_Fe_15r.png')

test <- ts_fullr_metadata %>%
  filter(ID != 'LpGtSum',
         ID != 'Mt',
         ID != 'amSi',
         ID != 'Kt',
         ID != 'Br',
         Year == 2024) %>% 
  full_join(FeFh) %>% 
  na.omit() %>% 
  ggplot() +
  facet_grid(cols = vars(Reservoir), scales = 'free_x') +
  geom_point(aes(Fe2Fh_mMgL, Coeffs, color = ID))

AlMetal <- metals2_long %>% 
  filter(Element == 'Al')

Al_FCR <- AlMetal %>% 
  filter(Reservoir == 'FCR')

Al_BVR <- AlMetal %>% 
  filter(Reservoir == 'BVR')

AlPlot1 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID == 'Kt') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  scale_y_continuous(limits = c(0, 0.20), sec.axis = sec_axis(transform = ~./2.5, name = 'Sediment Weight % Al')) +
  geom_bar(aes(Date, Coeffs, fill = ID), stat = 'identity', color = 'gray30') +
  scale_fill_manual(values = 'gray70') +
  geom_line(aes(Date, Proportion*2.5), data = Al_FCR) +
  ylab('LCF Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  xlab('') + ggtitle('FCR 2024')

AlPlot2 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID == 'Kt') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  scale_y_continuous(limits = c(0, 0.20), sec.axis = sec_axis(transform = ~./2.5, name = 'Sediment Weight % Al')) +
  geom_bar(aes(Date, Coeffs, fill = ID), stat = 'identity', color = 'gray30') +
  scale_fill_manual(values = 'gray70') +
  geom_line(aes(Date, Proportion*2.5), data = Al_BVR) +
  ylab('LCF Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  xlab('') + ggtitle('BVR 2024')




Si_FCR <- SSi %>% 
  filter(Reservoir == 'FCR')

Si_BVR <- SSi %>% 
  filter(Reservoir == 'BVR')


SiPlot1 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID == 'amSi') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  scale_y_continuous(limits = c(0, 0.20), sec.axis = sec_axis(transform = ~.*50, name = 'Soluble Si (mg/L)')) +
  geom_bar(aes(Date, Coeffs, fill = ID), stat = 'identity', color = 'gray30') +
  scale_fill_manual(values = 'gray90') +
  geom_line(aes(Date, AvgSSi_mgL/50), data = Si_FCR) +
  ylab('LCF Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  xlab('')

SiPlot2 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID == 'amSi') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  scale_y_continuous(limits = c(0, 0.20), sec.axis = sec_axis(transform = ~.*50, name = 'Soluble Si (mg/L)')) +
  geom_bar(aes(Date, Coeffs, fill = ID), stat = 'identity', color = 'gray30') +
  scale_fill_manual(values = 'gray90') +
  geom_line(aes(Date, AvgSSi_mgL/50), data = Si_BVR) +
  ylab('LCF Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  xlab('')



ComboPlot_a <- ggarrange(AlPlot1, AlPlot2, SiPlot1, SiPlot2, ncol = 2, nrow = 2,
                         labels = c('A', 'B', 'C', 'D'))

ggsave(ComboPlot_a, height = 9, width = 9, units = 'in',
       filename = 'PDF_Combo_Al_Si.png')


FCRSiFe <- SiFeMol %>% 
  filter(Reservoir == 'FCR')

BVRSiFe <- SiFeMol %>% 
  filter(Reservoir == 'BVR')

SiFullPlot1 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) + theme(legend.position = 'none') +
  ggtitle('FCR 2024') +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = Coeffs, fill = ID), color = 'gray30', just = 1) +
  scale_fill_manual(values = mycolors) +
  scale_y_continuous(sec.axis = sec_axis(name = 'Si/Fe(III) (mol/mol)', transform = ~.*2)) +
  geom_line(aes(Date, SiFe/2), color = 'black', data = FCRSiFe,
            linewidth = 1.1) +
  ylab('Proportion') +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  #ylab('Relative Percent of Fe-Bearing Minerals') +
  labs(fill = '') + xlab('')



SiFullPlot2 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'LpGtSum') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  #facet_grid(rows = vars(Year), cols = vars(Reservoir)) +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  geom_col(aes(x = Date, y = Coeffs, fill = ID), color = 'gray30', just = 1) +
  scale_y_continuous(sec.axis = sec_axis(name = 'Si/Fe(III) (mol/mol)', transform = ~.*2)) +
  geom_line(aes(Date, SiFe/2), color = 'black', data = BVRSiFe,
            linewidth = 1.1) +
  scale_fill_manual(values = mycolors) +
  #labels = c('Lepidocrocite', 'Goethite', 'Ferrihydrite')) +
  ylab('Proportion') +
  ggtitle('BVR 2024') + xlab('') +
  theme(legend.position = 'right') + labs(fill = '')


ComboPlotA <- ggarrange(SiFullPlot1, PropPlot1,
                        nrow = 2, ncol = 1, align = 'v', heights = c(2,1),
                        labels = c('A', 'C')) 

ComboPlotB <- ggarrange(SiFullPlot2, PropPlot2,
                        nrow = 2, ncol = 1, align = 'v', heights = c(2,1),
                        labels = c('B', 'D'))

ComboPlotC <- ggarrange(ComboPlotA, ComboPlotB, ncol = 2, widths = c(1,1.5))


MeanFe <- ts_fullr_metadata %>%
  filter(ID != 'amSi',
         ID != 'Kt',
         ID != 'Mt',
         ID != 'Br',
         Year == 2024) %>% 
  group_by(Reservoir, Date, Sample) %>% 
  summarise(mean = sum(mean, na.rm = TRUE),
            lower = sum(lower, na.rm = TRUE),
            upper = sum(upper, na.rm = TRUE)) %>% 
  ungroup()


PropPlot3 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'FCR',
         ID != 'amSi',
         ID != 'Kt',
         ID != 'Mt',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  #geom_hline(yintercept = SumAvg2$AvgSum, color = 'gray60', linetype = 2) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID)) +
  geom_line(aes(Date, mean), color = 'gray30', data = MeanFe %>% filter(Reservoir == 'FCR')) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper), color = 'gray30',
                  data = MeanFe %>% filter(Reservoir == 'FCR')) +
  #geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
  #                data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  #geom_line(aes(Date, LpGtSum), color = 'gray20',
  #          data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  scale_color_manual(values = mycolors2) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  #scale_y_continuous(limits = c(0, 0.4)) +
  theme(legend.position = 'right') + xlab('')

PropPlot4 <- ts_fullr_metadata %>%
  filter(Year == 2024 & Reservoir == 'BVR',
         ID != 'amSi',
         ID != 'Kt',
         ID != 'Mt',
         ID != 'Br') %>% 
  na.omit() %>% 
  ggplot() +
  theme_bw(base_size = 12) +
  #geom_hline(yintercept = SumAvg2$AvgSum, color = 'gray60', linetype = 2) +
  geom_line(aes(Date, mean, color = ID)) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper, colour = ID)) +
  geom_line(aes(Date, mean), color = 'gray30', data = MeanFe %>% filter(Reservoir == 'BVR')) +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper), color = 'gray30',
                  data = MeanFe %>% filter(Reservoir == 'BVR')) +
  #geom_pointrange(aes(x = Date, y = LpGtSum, ymin = LpGtCI_low, ymax = LpGtCI_up), colour = 'gray20',
  #                data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  #geom_line(aes(Date, LpGtSum), color = 'gray20',
  #          data = LpGtSum %>% filter(Year == 2024 & Reservoir == 'BVR')) +
  scale_color_manual(values = mycolors2) +
  ylab('Proportion') +
  scale_x_date(limits = c(as.Date('2024-04-01'), as.Date('2024-12-16')), 
               date_breaks = '2 months', date_labels = '%b') +
  #scale_y_continuous(limits = c(0, 0.4)) +
  theme(legend.position = 'right') + xlab('')



CI_plot <- ggarrange(PropPlot3, PropPlot4, nrow = 1)


ComponentsLong <- Components1 %>% 
  mutate(across(Fh:Mt, ~.x/max(.x, na.rm = TRUE)),
         amSi = amSi + 1,
         Br = Br + 2,
         Mt = Mt + 3,
         Lp = Lp + 4,
         Gt = Gt + 5,
         Fh = Fh + 6) %>% 
  pivot_longer(cols = c('Fh':'Mt'), values_to = 'Intensity',
               names_to = 'ID') %>% 
  mutate(ID = factor(ID, levels = c('Fh', 'Gt', 'Lp', 'Mt', 'Br', 'amSi', 'Kt')))

ComponentsPlot <- ComponentsLong %>% 
  ggplot() +
  geom_line(aes(x = r, y = Intensity, color = ID))



allData <- ts_fullr_metadata %>% 
  mutate(r = 30) %>% 
  full_join(ts_15r_metadata) %>% 
  mutate(r = factor(r, levels = c('15', '30')),
         Range = upper - lower)



ComparisonPlot1 <- allData %>% 
  filter(Year == 2024,
         ID != 'Mt', ID != 'amSi', ID != 'Kt', ID != 'Br',
         Reservoir == 'FCR') %>% 
  ggplot() +
  theme_bw() +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper,
                      colour = ID, shape = r)) +
  geom_line(aes(x = Date, y = mean, color = ID, linetype = r)) +
  scale_color_manual(values = mycolors3) +
  ggtitle('FCR')

ComparisonPlot2 <- allData %>% 
  filter(Year == 2024,
         ID != 'Mt', ID != 'amSi', ID != 'Kt', ID != 'Br',
         Reservoir == 'BVR') %>% 
  ggplot() +
  theme_bw() +
  geom_pointrange(aes(x = Date, y = mean, ymin = lower, ymax = upper,
                      colour = ID, shape = r)) +
  geom_line(aes(x = Date, y = mean, color = ID, linetype = r)) +
  scale_color_manual(values = mycolors3) +
  ggtitle('BVR')


ComboComparison <- ggarrange(ComparisonPlot1, ComparisonPlot2, nrow = 1,
                             legend = 'bottom', common.legend = TRUE)



RangeComparisonPlot1 <- allData %>% 
  filter(Year == 2024,
         ID != 'Mt', ID != 'amSi', ID != 'Kt', ID != 'Br',
         Reservoir == 'FCR') %>% 
  ggplot() +
  theme_bw() +
  geom_point(aes(x = Date, y = Range, colour = ID, shape = r)) +
  geom_line(aes(x = Date, y = Range, color = ID, linetype = r)) +
  scale_color_manual(values = mycolors3) +
  ggtitle('FCR')

RMSE <- allData %>% 
  distinct(RMSE, .keep_all = TRUE) %>% 
  filter(Year == 2024)

RMSEComparisonA <- RMSE %>% 
  filter(Reservoir == 'FCR') %>% 
  ggplot() +
  geom_point(aes(x = Date, y = RMSE, shape = r))

################

data_dir1 <- './APS/2024_FCR'

files1 <- list.files(path = data_dir1, full.names = TRUE)

final_df1 <- tibble()

for (file in files1) {
  nm <- tools::file_path_sans_ext(basename(file))
  
  new_data <- read_delim(file, show_col_types = FALSE, skip = 2) %>%
    mutate(Sample = nm)
  
  final_df1 <- final_df1 %>%
    rbind(new_data) %>% 
    mutate(Gr = Gr + 1)
}

metadata <- read_csv('./APS/SampleKey.csv') %>% 
  separate_wider_delim(cols = Reservoir_Date, delim = '_', names = c('Reservoir', 'Date')) %>% 
  mutate(Date = as.Date(Date),
         Reservoir = as.factor(Reservoir),
         Year = as.factor(Year)) %>% 
  rename('Sample' = 'ID')


plot1 <- final_df1 %>%
  full_join(metadata) %>% 
  filter(Year == 2024,
         Reservoir == 'FCR') %>% 
  ggplot() +
  geom_line(aes(x = r, y = Gr, color = Sample)) +
  ggtitle('FCR')




data_dir2 <- './APS/2024_BVR'

files2 <- list.files(path = data_dir2, full.names = TRUE)

final_df2 <- tibble()

for (file in files2) {
  nm <- tools::file_path_sans_ext(basename(file))
  
  new_data <- read_delim(file, show_col_types = FALSE, skip = 2) %>%
    mutate(Sample = nm)
  
  final_df2 <- final_df2 %>%
    rbind(new_data) %>% 
    mutate(Gr = Gr + 1)
}



plot2 <- final_df2 %>%
  full_join(metadata) %>% 
  filter(Year == 2024,
         Reservoir == 'BVR') %>% 
  ggplot() +
  geom_line(aes(x = r, y = Gr, color = Sample)) +
  ggtitle('BVR')




SynStudies <- read_csv('SyntheticStudiesList.csv')

SynStudies1 <- SynStudies %>% 
  mutate(Type = 'Pure Fe(II)',
         Type = if_else(SiFe_molmol > 0, 'Am. Silica', Type),
         Type = if_else(Al_molpercent > 0, 'Al(III) Sub', Type),
         Type = if_else(CFe_molmol > 0, 'OC Co-precip', Type),
         Degree = 0,
         Degree = if_else(SiFe_molmol > 0, SiFe_molmol, Degree),
         Degree = if_else(Al_molpercent > 0, Al_molpercent/100, Degree),
         Degree = if_else(CFe_molmol > 0, CFe_molmol, Degree),
         LogDegree = log10(Degree))

FCR_BVR_all <- FeFh %>%
  mutate(Date = if_else(Date == as.Date('2024-11-04'), as.Date('2024-11-05'), Date)) %>% 
  full_join(ts_15r_metadata) %>% 
  na.omit()

ExtentBoxPlot <- SynStudies1 %>% 
  ggplot() +
  geom_boxplot(aes(Type, Fh_pct, color = Type))

ExtentByTreatment <- SynStudies1 %>% 
  ggplot() +
  facet_wrap(facets = vars(Type)) +
  geom_point(aes(Fe2Fh_mMgL, Fh_pct, color = log10(Degree), size = log10(Degree + 0.1)), pch = 1) +
  scale_color_gradient(low = 'blue', high = 'red')

AlPlot <- SynStudies1 %>%
  filter(Type == 'Al(III) Sub') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, Fh_pct, color = Degree), pch = 1, size = 3) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('Al(III) Substitution') + guides(color = guide_colorbar('Al/Fe'))

SiPlot <- SynStudies1 %>%
  filter(Type == 'Am. Silica') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, Fh_pct, color = Degree), pch = 1, size = 3,
             position = position_dodge2(width = 0.3)) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradientn(colors = c('blue', 'red'), values = c(0,0.1,0.75,1)) +
  ggtitle('Am. Silica Ads.') + guides(color = guide_colorbar('Si/Fe'))

OCPlot <- SynStudies1 %>%
  filter(Type == 'OC Co-precip') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, Fh_pct, color = Degree), pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('OC Co-precip.') + guides(color = guide_colorbar('C/Fe'))

FeIIPlot <- SynStudies1 %>%
  filter(Type == 'Pure Fe(II)') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, Fh_pct), color = 'black', pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 3, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 5, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  ggtitle('Fe(II) Only')

FCRPlot <- FCR_BVR_all %>% 
  filter(ID == 'Fh', Reservoir == 'FCR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 0) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (HOx)')

BVRPlot <- FCR_BVR_all %>% 
  filter(ID == 'Fh', Reservoir == 'BVR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,2)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 2) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (Control)')

ExtentCombo <- ggarrange(AlPlot, SiPlot, 
                         OCPlot, FeIIPlot, 
                         FCRPlot, BVRPlot,
                         ncol = 2, nrow = 3, align = 'hv',
                         labels = c('A', 'B', 
                                    'C', 'D', 
                                    'E', 'F')) %>% 
  annotate_figure(top = text_grob('Ferrihydrite', size = 18))



#######

AlPlot2 <- SynStudies1 %>%
  filter(Type == 'Al(III) Sub') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Gt_pct, color = Degree), pch = 1, size = 3) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('Al(III) Substitution') + guides(color = guide_colorbar('Al/Fe'))

SiPlot2 <- SynStudies1 %>%
  filter(Type == 'Am. Silica') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Gt_pct, color = Degree), pch = 1, size = 3,
             position = position_dodge2(width = 0.3)) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradientn(colors = c('blue', 'red'), values = c(0,0.1,0.75,1)) +
  ggtitle('Am. Silica Ads.') + guides(color = guide_colorbar('Si/Fe'))

OCPlot2 <- SynStudies1 %>%
  filter(Type == 'OC Co-precip') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Gt_pct, color = Degree), pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('OC Co-precip.') + guides(color = guide_colorbar('C/Fe'))

FeIIPlot2 <- SynStudies1 %>%
  filter(Type == 'Pure Fe(II)') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Gt_pct), color = 'black', pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 3, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 5, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  ggtitle('Fe(II) Only')

FCRPlot2 <- FCR_BVR_all %>% 
  filter(ID == 'Gt', Reservoir == 'FCR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 0) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (HOx)')

BVRPlot2 <- FCR_BVR_all %>% 
  filter(ID == 'Gt', Reservoir == 'BVR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 2) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (Control)')

ExtentCombo2 <- ggarrange(AlPlot2, SiPlot2, 
                          OCPlot2, FeIIPlot2, 
                          FCRPlot2, BVRPlot2,
                          ncol = 2, nrow = 3, align = 'hv',
                          labels = c('A', 'B', 
                                     'C', 'D', 
                                     'E', 'F')) %>% 
  annotate_figure(top = text_grob('Goethite', size = 18))

######

AlPlot3 <- SynStudies1 %>%
  filter(Type == 'Al(III) Sub') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Lp_pct, color = Degree), pch = 1, size = 3) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('Al(III) Substitution') + guides(color = guide_colorbar('Al/Fe'))

SiPlot3 <- SynStudies1 %>%
  filter(Type == 'Am. Silica') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Lp_pct, color = Degree), pch = 1, size = 3,
             position = position_dodge2(width = 0.3)) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradientn(colors = c('blue', 'red'), values = c(0,0.1,0.75,1)) +
  ggtitle('Am. Silica Ads.') + guides(color = guide_colorbar('Si/Fe'))

OCPlot3 <- SynStudies1 %>%
  filter(Type == 'OC Co-precip') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Lp_pct, color = Degree), pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('OC Co-precip.') + guides(color = guide_colorbar('C/Fe'))

FeIIPlot3 <- SynStudies1 %>%
  filter(Type == 'Pure Fe(II)') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Lp_pct), color = 'black', pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 3, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 5, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  ggtitle('Fe(II) Only')

FCRPlot3 <- FCR_BVR_all %>% 
  filter(ID == 'Lp', Reservoir == 'FCR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 0) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (HOx)')

BVRPlot3 <- FCR_BVR_all %>% 
  filter(ID == 'Lp', Reservoir == 'BVR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 2) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (Control)')

ExtentCombo3 <- ggarrange(AlPlot3, SiPlot3, 
                          OCPlot3, FeIIPlot3, 
                          FCRPlot3, BVRPlot3,
                          ncol = 2, nrow = 3, align = 'hv',
                          labels = c('A', 'B', 
                                     'C', 'D', 
                                     'E', 'F')) %>% 
  annotate_figure(top = text_grob('Lepidocrocite', size = 18))

#####

AlPlot4 <- SynStudies1 %>%
  filter(Type == 'Al(III) Sub') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Mt_pct, color = Degree), pch = 1, size = 3) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  # geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #            data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('Al(III) Substitution') + guides(color = guide_colorbar('Al/Fe'))

SiPlot4 <- SynStudies1 %>%
  filter(Type == 'Am. Silica') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Mt_pct, color = Degree), pch = 1, size = 3,
             position = position_dodge2(width = 0.3)) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradientn(colors = c('blue', 'red'), values = c(0,0.1,0.75,1)) +
  ggtitle('Am. Silica Ads.') + guides(color = guide_colorbar('Si/Fe'))

OCPlot4 <- SynStudies1 %>%
  filter(Type == 'OC Co-precip') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Mt_pct, color = Degree), pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 3, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray30', pch = 5, size = 3,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  scale_color_gradient(low = 'blue', high = 'red') +
  ggtitle('OC Co-precip.') + guides(color = guide_colorbar('C/Fe'))

FeIIPlot4 <- SynStudies1 %>%
  filter(Type == 'Pure Fe(II)') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, Mt_pct), color = 'black', pch = 1, size = 3) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 3, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'FCR')) +
  #geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'gray40', pch = 5, size = 2,
  #data = FCR_BVR_all %>% filter(ID == 'Fh', Reservoir == 'BVR')) +
  ggtitle('Fe(II) Only')

FCRPlot4 <- FCR_BVR_all %>% 
  filter(ID == 'Mt', Reservoir == 'FCR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 0) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (HOx)')

BVRPlot4 <- FCR_BVR_all %>% 
  filter(ID == 'Mt', Reservoir == 'BVR') %>% 
  ggplot() + theme_bw() +
  scale_y_continuous(limits = c(0,100)) +
  scale_x_continuous(limits = c(0,20)) +
  geom_point(aes(Fe2Fh_mMgL, mean*100), color = 'black', size = 3, pch = 2) +
  scale_shape_manual(values = c(0, 2)) +
  ggtitle('This study (Control)')

ExtentCombo4 <- ggarrange(AlPlot4, SiPlot4, 
                          OCPlot4, FeIIPlot4, 
                          FCRPlot4, BVRPlot4,
                          ncol = 2, nrow = 3, align = 'hv',
                          labels = c('A', 'B', 
                                     'C', 'D', 
                                     'E', 'F')) %>% 
  annotate_figure(top = text_grob('Magnetite', size = 18))
