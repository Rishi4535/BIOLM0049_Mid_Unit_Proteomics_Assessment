library(stringr)
library(dplyr)
library(ggplot2)
library(vroom)
library(limma)
setwd("C:/01-RRRR/03-Proteomics and 3D Protein Structure/BIOLM0049 Mid Unit Assessment")

#Introducing our dataset
df_data <- vroom(file = "2025-01-14_ExampleDataset_Assessment_B.txt")

#viewing our dataset
View(head(df_data))
colnames(df_data)
table(df_data$Master)

#filtering our dataset
df_data_new <- 
  df_data %>%
  filter(Master == "IsMasterProtein")

table(df_data_new$Protein.FDR.Confidence..Combined)

df_data_new <- 
  df_data_new %>%
  filter(Protein.FDR.Confidence..Combined == "High" | Protein.FDR.Confidence..Combined == "Medium")

#creating a new query dataset
df_sample <- 
  data.frame(Raw.column.number = str_which(string = colnames(df_data_new),
                                           pattern = "Abundance..F"))

df_sample$Raw.column.name <- 
  colnames(df_data_new)[df_sample$Raw.column.number]


df_sample$Normalised.column.number <-  str_which(string = colnames(df_data_new), 
                                                 pattern = "Abundances..Normalized...F")

df_sample$Normalised.column.name <- 
  colnames(df_data_new)[df_sample$Normalised.column.number]

#Replicate and Conditions
df_sample$Replicate <-
  str_extract(string = df_sample$Raw.column.name,
              pattern = "(F1|F2|F3)")

df_sample$Condition <- 
  str_extract(string = df_sample$Raw.column.name, 
              pattern = "(Exp.B|Control.b)")

df_sample$SampleID <- paste0(df_sample$Replicate, sep="_", df_sample$Condition)


#visualisation functions
ggfig.format <- function(Data.DF, Sample.DF, Sample.ColnumsCol, Sample.SampleIDCol, Data.AccessionCol){
  
  temp.Data <- Data.DF
  
  colnames(temp.Data)[as.numeric(Sample.DF[,Sample.ColnumsCol])] <-
    Sample.DF[,Sample.SampleIDCol]
  
  temp.Data <-
    temp.Data[,c(str_which(colnames(temp.Data),
                           Data.AccessionCol),
                 as.numeric(Sample.DF[,Sample.ColnumsCol]))]
  
  temp.Data <- tidyr::pivot_longer(temp.Data,
                                   cols = -Data.AccessionCol)
  
  temp.Data$Condition <-
    str_extract(temp.Data$name,
                "^.+(?=_)")
  
  temp.Data$Replicate <-
    str_extract(temp.Data$name,
                "(?<=_).+$")
  return(temp.Data)
  
}

df_fig <- 
  ggfig.format(
    Data.DF = df_data_new,     
    # The dataframe containing all protein and abundance data
    Data.AccessionCol = "Accession", 
    # The column name in the protein dataframe containing the accession of each protein
    Sample.DF = df_sample,  
    # The dataframe containing all sample data
    Sample.ColnumsCol = "Raw.column.number",  
    # The column name in the sample dataframe which stores the column numbers of interest for each sample in the protein dataframe
    Sample.SampleIDCol = "SampleID" 
    # The column name in the sample dataframe containing the ID of each sample
  )

#log2 transforming our normalised abundance values
df_log2_data <-  
  df_data_new %>%
  mutate(across(df_sample$Normalised.column.number, log2),
         across(df_sample$Raw.column.number, log2))

df_log2_data$Abundances..Normalized...F2..126..Sample..Control.b %>%
  sum(na.rm = T)

#calculating principal components of our log2 transformed normalised data
# copy the whole dataframe before modifying
df_pca.in <-
  df_log2_data

# filter the columns to just the now-log2 transformed column numbers
df_pca.in <-
  df_pca.in[,df_sample$Normalised.column.number]

# perform the PCA analysis, the t() transforms the data such that each protein is a column, and each sample is a row
df_pca.out <- 
  prcomp(t(df_pca.in))

# We only need this one part of the analysis and can index it out of the full output using $
df_pca.out <- 
  df_pca.out$x

# Merge the data with df_sample to pull in individual sample info
df_pca.out <-
  merge(x = df_sample,
        by.x = "Normalised.column.name",
        y = df_pca.out,
        by.y = 0)

#visualising PCA
ggplot(data = df_pca.out,
       aes(x = PC1,
           y = PC2,
           colour = Condition,
           shape = Replicate))+
  geom_point()

ggplot(data = df_pca.out,
       aes(x = PC3,
           y = PC4,
           colour = Condition,
           shape = Replicate))+
  geom_point()

#T-Test
df_log2_data  <- 
  df_log2_data %>% 
  rowwise() %>% 
  mutate(
    Ttest_Conb.v.ExpB_p.value = t.test(x = c(Abundances..Normalized...F1..127..Sample..Exp.B,
                                             Abundances..Normalized...F2..127..Sample..Exp.B, 
                                             Abundances..Normalized...F3..127..Sample..Exp.B),
                                       y = c(Abundances..Normalized...F1..126..Sample..Control.b, 
                                             Abundances..Normalized...F2..126..Sample..Control.b, 
                                             Abundances..Normalized...F3..126..Sample..Control.b),paired=TRUE)$p.value
  )


df_log2_data  <- 
  df_log2_data %>% 
  rowwise() %>% 
  mutate(
    Ttest_Conb.v.ExpB_LogFCvalue = t.test(x = c(Abundances..Normalized...F1..127..Sample..Exp.B,
                                             Abundances..Normalized...F2..127..Sample..Exp.B, 
                                             Abundances..Normalized...F3..127..Sample..Exp.B),
                                       y = c(Abundances..Normalized...F1..126..Sample..Control.b, 
                                             Abundances..Normalized...F2..126..Sample..Control.b, 
                                             Abundances..Normalized...F3..126..Sample..Control.b),paired=TRUE)$estimate
  )

#median values
median_p_value <- median(
  df_log2_data$Ttest_Conb.v.ExpB_p.value,
  na.rm = TRUE
)

median_LogFC <- median(
  df_log2_data$Ttest_Conb.v.ExpB_LogFCvalue,
  na.rm = TRUE
)

df_log2_data$Ttest_Conb.v.ExpB_p.value %>%
  median(na.rm = TRUE)


df_log2_data$Ttest_Conb.v.ExpB_LogFCvalue %>%
  median(na.rm = TRUE)

#FDR value normalisation using BH
df_log2_data <- df_log2_data %>%
  mutate(
    Ttest_Conb.v.ExpB_FDR = p.adjust(
      Ttest_Conb.v.ExpB_p.value,
      method = "BH"
    )
  )

#LIMMA modelling

# create a numeric matrix of our abundance data
Mat.Data <- 
  df_log2_data %>%
  select(df_sample$Normalised.column.number)%>%
  as.matrix()

# add accession numbers as the row names so we can pair the output back with our main dataframe at the end
row.names(Mat.Data) <-
  df_log2_data$Accession

design    <- 
  model.matrix(~ 0 + Condition + Replicate, 
               data = df_sample)

# fit model
fit   <- lmFit(Mat.Data, 
               design)

contrast  <- makeContrasts( Exp.B.v.Control.b =   ConditionExp.B - ConditionControl.b,levels = design)

fits      <- contrasts.fit(fit, contrast)

ebFit     <- eBayes(fits)

limma.results  <-
  topTable(ebFit, coef = "Exp.B.v.Control.b", 
           adjust.method = 'fdr',
           number = Inf)

colnames(limma.results) <-
  paste0("LIMMA_Conb.v.ExpB_",colnames(limma.results))

# add to dataset
df_log2_data <-
  merge(x = df_log2_data,
        by.x = "Accession",
        all.x = T,
        y = limma.results,
        by.y = 0,
        all.y = F)

library(ggplot2)
library(dplyr)

volcano_df <- df_log2_data %>%
  mutate(
    Significant = LIMMA_Conb.v.ExpB_adj.P.Val < 0.05 &
      abs(LIMMA_Conb.v.ExpB_logFC) > 1
  )

ggplot(
  volcano_df,
  aes(
    x = LIMMA_Conb.v.ExpB_logFC,
    y = -log10(LIMMA_Conb.v.ExpB_adj.P.Val)
  )
) +
  geom_point(aes(color = Significant), alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("grey", "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano Plot (LIMMA: Exp.B vs Control.b)",
    x = "Log2 Fold Change",
    y = "-log10(FDR-adjusted p-value)"
  ) +
  theme_classic()
