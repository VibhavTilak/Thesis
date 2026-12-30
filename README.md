This is the process behind my thesis: *please ask the author before using any of the pieplines or information since it is still a work in progress and not published anywhere*

**ACOUSTIC DATA**

I have begun by analysing the simple acoustic data using a very simple code **Not AI-used code**. I simply pooled all acoustic observations and performed an NMDS analysis on them. This gives me a powerful cross-species comparison across different biogeographic barriers. I have also used a metric deltaP (Saffran et al and Lai Nai phung et al) paper. The best, shortest definition is a nonparametric measure of phenotypic differentiation that compares population medians using a joint CDF constructed across all populations.
For each trait, it measures the difference between populations in the percentile positions of their medians within the common distribution.
Distances across multiple traits can then be combined to quantify overall phenotypic divergence, with relatively low sensitivity to unequal sample sizes and variances. **This calculates the multivariate distances from scratch** 

**Please see the section for details: https://github.com/VibhavTilak/Thesis/tree/Thesis_analyses/Acoustic_analyses**

**GENOMIC DATA**
I use a very simple rationale for this analysis. I want to enable cross-species comparisons, e.g., Species A has a greater genetic distance than Species B. Thus, I have ensured that the genetic distance is calculated across SNPs from the same sites across all 11 species. So the very first step is to obtain ddRAD data for all individuals in the designated biogeographic zones. After receiving the data, the raw reads were trimmed with Trimmomatic, and the trimmed reads were then mapped to the same reference genome for *Corvus corax*. This was chosen from the Corvidae family, which served as an outgroup using the MRCA (most recent common ancestor). Then, after mapping (sorting and filtering the mapped reads; skipping the indel realignment process and the PCR duplicate removal), I intersected the sites so that common sites across all the genomes were pooled; the site file was specified, and ANGSD was run on this site file. Now, after receiving the SNPs from this site file, the PCAangsd pipeline was run to get the PCA covariance matrix and pairwise genetic distances across each individual using ngsDist. The mean of these pairwise distances was then calculated, and the values were reported:  *mean +- SD*
**For details of the bash scripts and the R code used to plot, see the section:  https://github.com/VibhavTilak/Thesis/tree/Thesis_analyses/Genomic_analyses**

**PLUMAGE DATA**
The rationale for this is explained in this short 35-minute video : **https://drive.google.com/file/d/1Ih1-x96UdGvpBzlEcX35mOEwzmu6YXDr/view?usp=sharing**. Here is the ppt used for it as well: **https://docs.google.com/presentation/d/19P7SAhD3t1vuUQuTJ_1fMp7nStgpR-MZ0ju3cpAyFHw/edit?usp=sharing**. Heres a doc explaning the rationale the crux behind it: **https://docs.google.com/document/d/1eZb1y_LvylmNNNEtMd_IUA08Yz3edX90B-SJms4GoFc/edit?tab=t.0**
I have planned to propose this pipeline as a separate pipeline to analyse the **citizen-science images**. The AI usage is flagged in the code, and the prompts are given as well! please see the section: **https://github.com/VibhavTilak/Thesis/tree/Thesis_analyses/Plumage_analyses**
