# VBCS-1423
repo for Vial Trick analysis code



**Vial trick sample:** a small vial is place in reagent bottle to offset the dead volume required to a primary antibody fillable bottle on our automated IHC stainer
 
**Full volume sample:** contains about $600 \mu L$ of dead volume
 
**Experiment:** DAB stain TMA slides and assess for differences between "vial trick" and full volume samples (control)
 
**Measure:** Our outcome of interest is the H-score (“Histo-score”) from image data of DAB stained TMA slides, 'where the intensity of staining is multiplied by the percentage (P) of cells staining negative (0), weak (1+), moderate (2+), and strong (3+) in the following equation, giving an analytical range for 0 to 300.14)' [5 cited in 6]. Due to evidence of non-normality, we transformed the H-score via the method below:

                                 transformed h-score =  log10(`H-score` + 0.1*min_h)

Where min_h = the minimum non-zero h-score

**Methods:**

Using the transformed H-score value, we fit a robust linear model (via MASS_7.3-65) adjusted for the interaction between tissue type and Full vs. Vial group. We followed with an ordinary least squares model adjusted for the same covariates to assess model performance - this performed well via QQplot results, but did identify potential influential outliers. For this reason, we feel confident that the robust linear model appropriately accommodates for these outliers through its iteratively re-weighted least squares method [2]. We applied the Benjamini Hocheburg multiple test correction to p-values to account for potential positives when assessing comparisons across the two groups (full vs. vial) for 20 (21 in premier lab data) different tissue types [1]. Both unadjusted and adjusted p-values (FDR) are reported. 


**VAI TMA SLIDE Results:** 
The model indicated a statistically significant difference in H-score for D-4 colon tissue between the vial trick and full volume groups (FDR < 0.0001). After back-transformation, the estimated offset-adjusted H-score was 3.37 times higher in the vial trick group than in the full volume reference group, corresponding to an approximately 237% increase. P-values were adjusted using the Benjamini–Hochberg procedure to control the false discovery rate across tissue types.

**PREMIER LAB RESULTS:** 
The results of our models indicated a statistically significant difference in H-score for C-2 tissue between the vial trick and full volume groups (FDR = 0.001). The estimated offset-adjusted H-score in the vial trick group was 0.57 times that of the full volume group, corresponding to an approximately 43% decrease. Equivalently, the estimated H-score in the full volume group was approximately 1.75 times—or 75% higher than—that of the vial trick group. P-values were adjusted using the Benjamini–Hochberg procedure to control the false discovery rate across tissue types.

Notes on results: we can observe via adj. P-values that there are few statistically signficant differences between groups for our cancer types. It is important to also note that the FCs observed are all close to 1, indicating that transformed* h-score values show low to/no meaningful difference between groups. The closer to 1 that our FC is, the more similar our groups are. ALSO NOTE that we have *not* tested for equivalence with these tests, so it is not appropriate to conclude that h-scores* across groups are *equivalent*. 


**Ad Hoc testing**
Second-generation p-values (SGPVs) were calculated to complement the FDR-adjusted p-values by incorporating a prespecified threshold for practical significance. Changes smaller than 1.2-fold in either direction—that is, between a 1.2-fold decrease and a 1.2-fold increase—were considered practically null. On the log10 scale used in the model, this corresponded to a null interval of approximately [−0.079, 0.079]. The SGPV results were consistent with the FDR-adjusted p-values: D-4 tissue samples processed by VAI and C-2 tissue samples processed by Premier Labs demonstrated statistically significant and meaningfully non-null differences between the standard and modified vial-loading techniques (SGPV = 0; FDR < 0.05).
In an exploratory post-hoc analysis, the two one-sided tests (TOST) procedure was used to assess equivalence between the standard and modified vial-loading techniques (vial trick; Lakens et al. [3]). The equivalence bounds represented a maximum allowable difference of 1.2-fold in either direction.
The TOST analysis did not establish equivalence between the standard and modified vial-loading techniques for the tested comparisons (BH-adjusted TOST p-values > 0.05). This indicates insufficient evidence to conclude equivalence rather than evidence that the two techniques are nonequivalent.

**Citations::**         

[1] Chen SY, Feng Z, Yi X. A general introduction to adjustment for multiple comparisons. J Thorac Dis. 2017 Jun;9(6):1725-1729. doi: 10.21037/jtd.2017.05.34. PMID: 28740688; PMCID: PMC5506159.        

[2] Introduction to SAS. UCLA: Statistical Consulting Group. 
from https://stats.oarc.ucla.edu/sas/modules/introduction-to-the-features-of-sas/ (accessed June 2, 2026).  

[3] Lakens, D. (2017). Equivalence Tests: A Practical Primer for t Tests, Correlations, and Meta-Analyses: A Practical Primer for t Tests, Correlations, and Meta-Analyses. Social Psychological and Personality Science, 8(4), 355-362. https://doi.org/10.1177/1948550617697177


[4] Lakens, D., & Delacre, M. (2018, August 28). Equivalence Testing and the Second Generation P-Value. https://doi.org/10.31234/osf.io/7k6ay 


[5]  McCarty KS, Szabo E, Flowers JL, et al. Use of a monoclonal anti-estrogen receptor antibody in the immunohistochemical evaluation of human tumors. Cancer Res. 1986;46:4244s–4248s.


[6] Price P, Ganugapati U, Gatalica Z, Kakadekar A, Macpherson J, Quenneville L, Rees H, Slodkowska E, Suresh J, Yu D, Lim HJ, Torlakovic EE. Reinventing Nuclear Histo-score Utilizing Inherent Morphologic Cutoffs: Blue-brown Color H-score (BBC-HS). Appl Immunohistochem Mol Morphol. 2023 Aug 1;31(7):500-506. doi: 10.1097/PAI.0000000000001095. Epub 2023 Jan 10. PMID: 36625446; PMCID: PMC10396076.


[7] Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth edition. Springer, New York. ISBN 0-387-95457-0, https://www.stats.ox.ac.uk/pub/MASS4/.

