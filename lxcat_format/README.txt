================================================================================
LXCat Format Hydrogen Cross Section Data
================================================================================

Source:
  T. Tabata and T. Shirai,
  "Analytic Cross Sections for Collisions of H+, H2+, H3+, H, H2, and H-
   with Hydrogen Molecules",
  Atomic Data and Nuclear Data Tables 76, 1-25 (2000).

Files:
  - hydrogen.react: Reaction config
  - H2_XX_*.txt: Cross section data

Reactions:
--------------------------------------------------------------------------------
No.   Type            Process                                            Thresh(eV)  
--------------------------------------------------------------------------------
6     IONIZATION      H++H2->fastH                                       2.500e+00   
8     EXCITATION      H++H2->Ha(total)                                   3.000e+01   
10    ELASTIC         H++H2->momentum_transfer                           0.000e+00   
11    IONIZATION      H2++H2->H3++H                                      0.000e+00   
12    IONIZATION      H2++H2->slowH2+                                    0.000e+00   
14    IONIZATION      H2++H2->fastH+                                     5.000e+00   
16    EXCITATION      H2++H2->Ha(total)                                  4.000e+02   
18    IONIZATION      H3++H2->fastH+                                     1.100e+01   
19    IONIZATION      H3++H2->fastH2+                                    1.550e+01   
20    IONIZATION      H3++H2->fastH                                      1.550e+01   
21    IONIZATION      H3++H2->fastH2                                     0.000e+00   
23    EXCITATION      H3++H2->Ha(total)                                  6.200e+01   
25    ELASTIC         H3++H2->momentum_transfer                          0.000e+00   
30    IONIZATION      H+H2->slowH2+                                      2.100e+01   
31    IONIZATION      H+H2->fastH+                                       2.000e+01   
33    EXCITATION      H+H2->Ha(total)                                    2.300e+01   
36    ELASTIC         H+H2->momentum_transfer                            0.000e+00   
38    IONIZATION      H2+H2->fastH2+                                     3.200e+01   
43    IONIZATION      H2+H2->fastH+                                      2.000e+01   
44    EXCITATION      H2+H2->Ha(total)                                   1.100e+01   
46    ELASTIC         H2+H2->momentum_transfer                           0.000e+00   
