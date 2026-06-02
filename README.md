# VBCS-1423
repo for Vial Trick analysis code



**Vial trick sample:** a small vial is place in reagent bottle to offset the dead volume required to a primary antibody fillable bottle on our automated IHC stainer
 
**Full volume sample:** contains about $600 \mu L$ of dead volume
 
**Experiment:** DAB stain TMA slides and assess for differences between "vial trick" and full volume samples (control)
 
**Measure:** Our outcome of interest is the H-score (“Histo-score”) from image data of DAB stained TMA slides, 'where the intensity of staining is multiplied by the percentage (P) of cells staining negative (0), weak (1+), moderate (2+), and strong (3+) in the following equation, giving an analytical range for 0 to 300.14)' [3 cited in 4]. Due to evidence of non-normality, we transformed the H-score via the method below:

                                 transformed h-score =  log10(`H-score` + 0.1*min_h)

Where min_h = the minimum non-zero h-score

**Methods:**

Using the transformed H-score value, we fit a robust linear model (via MASS_7.3-65) adjusted for the interaction between tissue type and Full vs. Vial group. We followed with an ordinary least squares model adjusted for the same covariates to assess model performance - this performed well via QQplot results, but did identify potential influential outliers. For this reason, we feel confident that the robust linear model appropriately accommodates for these outliers through its iteratively re-weighted least squares method [2]. We applied the Benjamini Hocheburg multiple test correction to p-values to account for potential positives when assessing comparisons across the two groups (full vs. vial) for 20 (21 in premier lab data) different tissue types [1]. Both unadjusted and adjusted p-values (FDR) are reported. 


**VAI TMA SLIDE Results:** 
The results of our model indicate a statistically significant difference in transformed* h-score for colon tissue type D-4 when comparing the vial trick group to the full volume group (reference group) (FDR < 0.0001). In D-4 tissue, we observe about a 69% increase (1.7 fold change difference) in transformed h-score for the vial group compared to the full volume group, note that this is after a Benjamini Hochberg false discovery rate correction for multiple testing across many tissue types. 

**PREMIER LAB RESULTS:** 
The results of our models indicate a statistically significant increase in transformed H-Score for the full group compared to the vial group in the C-2 Tissue Type (FC = 1.27, FDR < 0.05). We observe that the full group for the C-2 tissue displays an approx. increase in transfomred h-score of ≈ 27% compared to the vial group. Note that p-values were adjusted via Benjamini Hochberg false discovery rate for multiple testing across many tissue types.

Notes on results: we can observe via adj. P-values that there are few statistically signficant differences between groups for our cancer types. It is important to also note that the FCs observed are all close to 1, indicating that transformed* h-score values show low to/no meaningful difference between groups. The closer to 1 that our FC is, the more similar our groups are. ALSO NOTE that we have *not* tested for equivalence with these tests, so it is not appropriate to conclude that h-scores* across groups are *equivalent*. 


**Citations::**         

[1] Chen SY, Feng Z, Yi X. A general introduction to adjustment for multiple comparisons. J Thorac Dis. 2017 Jun;9(6):1725-1729. doi: 10.21037/jtd.2017.05.34. PMID: 28740688; PMCID: PMC5506159.        

[2] Introduction to SAS. UCLA: Statistical Consulting Group. 
from https://stats.oarc.ucla.edu/sas/modules/introduction-to-the-features-of-sas/ (accessed June 2, 2026).    

[3]  McCarty KS, Szabo E, Flowers JL, et al. Use of a monoclonal anti-estrogen receptor antibody in the immunohistochemical evaluation of human tumors. Cancer Res. 1986;46:4244s–4248s.      

[4] Price P, Ganugapati U, Gatalica Z, Kakadekar A, Macpherson J, Quenneville L, Rees H, Slodkowska E, Suresh J, Yu D, Lim HJ, Torlakovic EE. Reinventing Nuclear Histo-score Utilizing Inherent Morphologic Cutoffs: Blue-brown Color H-score (BBC-HS). Appl Immunohistochem Mol Morphol. 2023 Aug 1;31(7):500-506. doi: 10.1097/PAI.0000000000001095. Epub 2023 Jan 10. PMID: 36625446; PMCID: PMC10396076.    

[5] Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth edition. Springer, New York. ISBN 0-387-95457-0, https://www.stats.ox.ac.uk/pub/MASS4/.
