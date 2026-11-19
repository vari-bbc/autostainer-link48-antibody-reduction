# VBCS-1423

**Vial trick sample:** a small vial is place in reagent bottle to offset the dead volume required to a primary antibody fillable bottle on our automated IHC stainer
 
**Full volume sample:** contains about $600 \mu L$ of dead volume
 
**Experiment:** DAB stain TMA slides and assess for differences between "vial trick" and full volume samples (control)
 
**Measure:** Our outcome of interest is the H-score 

**Methods:** 
Our measurement was the H-score obtained from the image analysis described above. Within a tissue type, H-scores showed evidence of non-normality and noticeably different spread between standard vials (Full) and reduced volume vials (Vial), both important assumptions in statistical modelling. We assessed variance differences across groups and within tissue types using the Levene’s test (via car v.3.1-5). This tests if there is a significant difference in the spread of H-Score values across groups. We then fit non-parametric models that account for violations of variance assumptions that could produce biased estimates if using traditional parametric methods. 

Statistical models include samples from cores of the same grid location across arrays. H-scores showed evidence of non-normality and noticeably different spread between the “full” and “vial” configurations, both important assumptions in statistical modelling. We assessed variance differences across groups and within core locations using the Levene’s test (via car v.3.1-5). This tests if there is a significant difference in the spread of H-score values across groups. We then fit non-parametric models that account for violations of variance assumptions that could produce biased estimates if using traditional parametric methods. We fit a linear mixed effects model per core location, using varIdent() [6] to allow separate variances for the two groups and including a random effect for repeated samples from the same tissue. All models were fit with nlme v. 3.1-169. Model assumptions were assessed using normal QQ plots of the standardized residuals which showed no substantial deviations from normality.   

For each core-specific model, we used a permutation test to assess the overall effect of group on H-score ( PermTest() in pgirmess v. 2.0.3 [7,8]. To account for multiple comparisons across the two groups in 20 tissue types in site 1 (21 at Site 2), we applied the Benjamini-Hochberg (FDR) correction to all p-values

**Code Execution:**
Code was generated to save figures and data to specific folders when running. Make sure to update sections with where data is stored or preferred storage location. 

**Citations::**         

[1] Taylor CR, Rudbeck L, Corporation D. Immunohistochemical staining methods. Sixth edition. ed. Denmark: DAKO Corporation; 2013. English. (IHC guidebooks).  

[2]	Bankhead P, Loughrey MB, Fernandez JA, et al. QuPath: Open source software for digital pathology image analysis. Sci Rep. 2017 Dec 4;7(1):16878. 

[3]	Schmidt U, Weigert M, Broaddus C, et al., editors. Cell Detection with Star-Convex Polygons2018; Cham: Springer International Publishing; (Medical Image Computing and Computer Assisted Intervention – MICCAI 2018. 

[4]	McCarty KS, Jr., Szabo E, Flowers JL, et al. Use of a monoclonal anti-estrogen receptor antibody in the immunohistochemical evaluation of human tumors. Cancer Res. 1986 Aug;46(8 Suppl):4244s-4248s. 

[5]	Price P, Ganugapati U, Gatalica Z, et al. Reinventing Nuclear Histo-score Utilizing Inherent Morphologic Cutoffs: Blue-brown Color H-score (BBC-HS). Appl Immunohistochem Mol Morphol. 2023 Aug 1;31(7):500-506. 

[6]	Pinheiro J, Bates D, Team RC. nlme: Linear and Nonlinear Mixed Effects Models doi:10.32614/CRAN.package.nlme. R package version 3.1-171 2026. 

[7]	Giraudoux P. pgirmess: Spatial Analysis and Data Mining for Field Ecologists. R package version 2.0.3. 2024. 

[8]	Kohl M. MKinfer: Inferential Statistics. R package version 1.4. 2026. 

[9]	Chen SY, Feng Z, Yi X. A general introduction to adjustment for multiple comparisons. J Thorac Dis. 2017 Jun;9(6):1725-1729. 

[10]	Grit JL, Turner L, Essenburg CJ, et al. Ex Vivo Patient-Derived Explant Model for Neurofibromatosis Type 1–Related Cutaneous Neurofibromas. Journal of Investigative Dermatology. 2024;144(9):2052-2065.e8. 
