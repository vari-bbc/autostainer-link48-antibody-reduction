# VBCS-1423

**Vial trick sample:** a small vial is place in reagent bottle to offset the dead volume required to a primary antibody fillable bottle on our automated IHC stainer
 
**Full volume sample:** contains about $600 \mu L$ of dead volume
 
**Experiment:** DAB stain TMA slides and assess for differences between "vial trick" and full volume samples (control)
 
**Measure:** Our outcome of interest is the H-score 

**Methods:** 
Our measurement was the H-score obtained from the image analysis described above. Within a tissue type, H-scores showed evidence of non-normality and noticeably different spread between standard vials (Full) and reduced volume vials (Vial), both important assumptions in statistical modelling. We assessed variance differences across groups and within tissue types using the Levene’s test (via car v.3.1-5). This tests if there is a significant difference in the spread of H-Score values across groups. We then fit non-parametric models that account for violations of variance assumptions that could produce biased estimates if using traditional parametric methods. 

For site 1, we fit a linear mixed effects model per tissue type, using varIdent() to allow separate variances for the Full and Vial groups and including a random effect for repeated samples from the same patient. Site 2 did not contain repeated patient samples, so we fit a generalized least squares model adjusted for group as a fixed effect, again, including varIdent() to model group-specific variances. All models were fit with nlme v. 3.1-169, and performed well when analysing diagnostics from QQplots.  

We perfomred a permutation test on the group predictor in each tissue-specific model to to assess whether group is associated with H-score (site 1 via PermTest() in pgirmess v. 2.0.3, site 2 via MKinfer v.1.4). To account for multiple comparisons across the two groups in 20 tissue types in site 1 (21 at site 2), we applied the Benjamini-Hochberg correction to all p-values [1].  

**Code Execution:**
Code was generated to save figures and data to specific folders when running. Make sure to update sections with where data is stored or preferred storage location. 

**Citations::**         

[1] Chen SY, Feng Z, Yi X. A general introduction to adjustment for multiple comparisons. J Thorac Dis. 2017 Jun;9(6):1725-1729. doi: 10.21037/jtd.2017.05.34. PMID: 28740688; PMCID: PMC5506159. 

[2] Giraudoux P (2024). pgirmess: Spatial Analysis and Data Mining for Field Ecologists. R package version 2.0.3, https://github.com/pgiraudoux/pgirmess. 

[3] Introduction to SAS. UCLA: Statistical Consulting Group. 
from https://stats.oarc.ucla.edu/sas/modules/introduction-to-the-features-of-sas/ (accessed June 2, 2026).  

[4] Kohl M (2026). MKinfer: Inferential Statistics. R package version 1.4, https://github.com/stamats/MKinfer.

[5] Price P, Ganugapati U, Gatalica Z, Kakadekar A, Macpherson J, Quenneville L, Rees H, Slodkowska E, Suresh J, Yu D, Lim HJ, Torlakovic EE. Reinventing Nuclear Histo-score Utilizing Inherent Morphologic Cutoffs: Blue-brown Color H-score (BBC-HS). Appl Immunohistochem Mol Morphol. 2023 Aug 1;31(7):500-506. doi: 10.1097/PAI.0000000000001095. Epub 2023 Jan 10. PMID: 36625446; PMCID: PMC10396076.

[6] Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth edition. Springer, New York. ISBN 0-387-95457-0, https://www.stats.ox.ac.uk/pub/MASS4/.

