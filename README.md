# EDCs_PlacentalMicroRNAs
The code in this repository is related to the following manuscript. Descriptions of each code document are below. 

Title: Integration of Chemical Screening and Multi-Omic Profiling to Evaluate Associations Between Prenatal Endocrine Disrupting Chemical Exposure and Post-Transcriptional Gene Regulation in the Placenta

Authors: Samantha Lapehn, Mariana Parenti, Evan J. Firsick, Drew B. Day, James MacDonald, Theo Bammler, Kaja Z. LeWinn, Qi Zhao, Sheela Sathyanarayana, Alison G. Paquette*

*: Corresponding Author

## Code Documents: 

### Data Cleaning: 
##### OPE_Phthalate_Covariate_DataCleaning_N712.Rmd
- This code prepares urinary OPE and phthalate data using a geometric mean and clean covariates. The resulting N=712 data was used for OPE and Phthalate individual metabolite and mixture analyses.

##### Male_OPE_Phthalate_Covariate_DataCleaning_N353.Rmd
- This code prepares urinary OPE and phthalate data using a geometric mean and clean covariates. The resulting N=353 male stratified data was used for OPE and Phthalate individual metabolite and mixture analyses.

##### Female_OPE_Phthalate_Covariate_DataCleaning_N353.Rmd
- This code prepares urinary OPE and phthalate data using a geometric mean and clean covariates. The resulting N=359 female stratified data was used for OPE and Phthalate individual metabolite and mixture analyses.

##### microRNA_DataProcessing_N712.Rmd
- This code prepares the microRNA sequencing data for the N=712 analyses for OPEs and Phthalates.
  
##### Female_microRNA_DataProcessing_N317.Rmd
- This code prepares the microRNA sequencing data for the N=317 analyses for PAHs in female stratified analysis.
  
##### Male_microRNA_DataProcessing_N296.Rmd
- This code prepares the microRNA sequencing data for the N=296 analyses for PAHs in male stratified analysis.

##### Female_microRNA_DataProcessing_N359.Rmd
- This code prepares the microRNA sequencing data for the N=359 analyses for OPEs and phthalates in female stratified analysis.

##### Male_microRNA_DataProcessing_N353.Rmd
- This code prepares the microRNA sequencing data for the N=353 analyses for OPEs and Phthalates in male stratified analysis.

##### microRNA_DataProcessing_N712.Rmd
- This code prepares the microRNA sequencing data for the N=613 analyses for PAHs and “All EDCs”.

##### PAH_Covariate_DataCleaning_N613.Rmd
- This code prepares urinary PAH data and cleans covariates. The resulting N=613 data was used for PAH analyses and “All EDC” mixtures.

### Individual Metabolite Analyses:
##### OPE_Phthalate_IndividualMetabolite_microRNA_DEGAnalysis_N712.Rmd
- This code performs differential microRNA expression analysis for prenatal OPE and phthalate exposures as individual metabolites. 

##### OPE_Phthalate_MaleStratified_IndividualMetabolite_microRNA_DEGAnalysis_N712.Rmd
- This code performs differential microRNA expression analysis for prenatal OPE and phthalate exposures as individual metabolites. 

##### OPE_Phthalate_FemaleStratified_IndividualMetabolite_microRNA_DEGAnalysis_N712.Rmd
- This code performs differential microRNA expression analysis for prenatal OPE and phthalate exposures as individual metabolites. 
##### PAH_IndividualMetabolite_microRNA_DEGAnalysis_N613.Rmd
- This code performs differential microRNA expression analysis for prenatal PAH exposures as individual metabolites.
  
##### PAH_MaleStratified_IndividualMetabolite_microRNA_DEGAnalysis_N296.Rmd
- This code performs differential microRNA expression analysis for prenatal PAH exposures as individual metabolites in a male-stratified subset. 

##### PAH_FemaleStratified_IndividualMetabolite_microRNA_DEGAnalysis_N317.Rmd
- This code performs differential microRNA expression analysis for prenatal PAH exposures as individual metabolites in a female-stratified subset. 

### Mixture Analyses: 
##### QGComp_OPEPhthalates_N712.Rmd
- Performs QGComp mixtures analysis for OPE metabolites and Phthalate metabolites separately.

##### Interpret_QGComp_OPEPhthalates_N712.Rmd
- Interpretation of OPE and Phthalate QGComp mixture analyses.

##### Male_QGComp_OPEPhthalates_N353.Rmd
- Performs QGComp mixtures analysis for OPE metabolites and Phthalate metabolites separately in a male stratified population.

##### Male_Interpret_QGComp_OPEPhthalates_N353.Rmd
- Interpretation of OPE and Phthalate QGComp mixture analyses in male stratified subset.

##### Female_QGComp_OPEPhthalates_N359.Rmd
- Performs QGComp mixtures analysis for OPE metabolites and Phthalate metabolites separately in a female stratified population.

##### Female_Interpret_QGComp_OPEPhthalates_N359.Rmd
- Interpretation of OPE and Phthalate QGComp mixture analyses in female stratified subset.

##### PAHs_QGComp_N613.Rmd
- Performs QGComp mixtures analysis and interpretation for PAH metabolites.

##### Male_PAHs_QGComp_N296.Rmd
- Performs QGComp mixtures analysis and interpretation for PAH metabolites in a male stratified population.

##### Female_PAHs_QGComp_N317.Rmd
- Performs QGComp mixtures analysis and interpretation for PAH metabolites in a female stratified population.

##### AllEDC_QGComp_N613.Rmd
- Performs QGComp mixtures analysis and interpretation for the ‘All EDC’ mixture (OPEs, PAHs, Phthalates) metabolites.

##### Male_AllEDC_QGComp_N296.Rmd
- Performs QGComp mixtures analysis and interpretation for the ‘All EDC’ mixture (OPEs, PAHs, Phthalates) metabolites in a male stratified subset.

##### Female_AllEDC_QGComp_N317.Rmd
- Performs QGComp mixtures analysis and interpretation for the ‘All EDC’ mixture (OPEs, PAHs, Phthalates) metabolites in a female stratified subset.

### miRNA-mRNA Network Analysis: 
##### AllEDC_miRNAmRNANetwork.Rmd
- Overlays results of our AllEDC mixture analyses with the placenta specific miRNA-mRNA network and prepares input for Cytoscape visualization. 

##### OPEs_miRNAmRNANetwork.Rmd
- Overlays results of our OPE analyses with the placenta specific miRNA-mRNA network and prepares input for Cytoscape visualization.

##### PAHs_miRNAmRNANetwork.Rmd
- Overlays results of our PAH analyses with the placenta specific miRNA-mRNA network and prepares input for Cytoscape visualization. 

##### Phthalates_miRNAmRNANetwork.Rmd
- Overlays results of our Phthalate analyses with the placenta specific miRNA-mRNA network and prepares input for Cytoscape visualization. 

### Summary Figure Table Preparation: 
##### EDC_CorrelationPlot.Rmd
- Constructs the EDC correlation plot in Figure S5.

##### EDC_Boxplot.Rmd
- Construction of EDC boxplot for Figure 1 using specific-gravity adjusted concentrations.

##### AllResults_Mixtures_SuppTablePrep.Rmd
- Save full results of mixtures analyses into an excel file as Table S6.

##### AllResults_IndividualMetabolites_SuppTablePrep.Rmd
- Save full results of individual metabolite analyses into an excel file as Table S5.

##### CircosPlot.R
- Construction of Figure 2 Circos Plot. 

##### OPEPhthalate_SGAdjustment_forTablesFigures.Rmd
- Adjusts OPE and phthalate data for specific gravity. These values are only presented in tables/figures. Models included SG as a covariate and did not adjust the concentrations directly. 

##### OPEPhthalate_SGAdjustment_forBelowLODTable.Rmd
- Adjusts the OPE and phthalate metabolites with less than 70% of participants above the limit of detection for specific gravity. These values are only presented in the supplemental summary table of metabolites that were below this LOD threshold. 

##### PAH_SGAdjustment_forTablesFigures.Rmd
- Adjusts PAH data for specific gravity. These values are only presented in tables/figures. Models included SG as a covariate and did not adjust the concentrations directly. 

##### PAH_SGAdjustment_forBelowLODTable.Rmd
- Adjusts the PAH metabolites with less than 70% of participants above the limit of detection for specific gravity. These values are only presented in the supplemental summary table of metabolites that were below this LOD threshold. 

##### PathwayAnalysisFigure.Rmd
- This code prepares the pathway analysis heatmap for Figure 3.


