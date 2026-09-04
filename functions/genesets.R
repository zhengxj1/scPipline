geneSets <- list()

#肿瘤趋化####
geneSets$T_NK_Recruitment <- c(
  "CXCL9", "CXCL10", "CXCL11", "CCL3", "CCL4", "CCL5", "XCL1", "XCL2"
)

geneSets$Macrophage_Recruitment <- c(
  "CCL2", "CCL7", "CCL8", "CCL13", "CCL15", "CSF1", "SPP1"
)

geneSets$Treg_Recruitment <- c(
  "CCL17", "CCL22", "CCL1", "CCL28"
)
geneSets$Neutrophil_MDSC_Recruitment <- c(
  "CXCL1", "CXCL2", "CXCL3", "CXCL5", "CXCL6", "CXCL8"
)
geneSets$DC_Recruitment <- c(
  "CCL20", "CCL19", "CCL21", "FLT3LG"
)
geneSets$Stroma <- c(
  "CXCL12", "CALCA", "ADM", "VEGFA", "TGFB1","MMP2", "MMP9", "COL1A1", "FN1", "LDHA", "SLC2A1", "HIF1A"
)
geneSets$Checkpoint_Inhibition <- c(
  "CD274", "PDCD1LG2", "FGL1", "VSIR", "VTCN1", "CD47", "PVRL2", "PVR"
)
geneSets$markergene=c('ASCL1','NEUROD1',
                      'POU2F3','ASCL2',
                      'YAP1','HNF4A')



####Steam genes####
genes_to_check= c('ASCL1','TFF3','SOX4','KLF6',
                  'NEUROD1','NEUROD4',
                  'POU2F3','ASCL2','SOX9','YBX3','HOXC10',
                  'YAP1','HNF4A',
                  'MYC','MYCN','MYCL',
                  'NOTCH1',
                  "EPCAM","KRT8","KRT18",'CD3D','CD3E','CLDN18',
                  "COL1A1","DCN","LUM","FAP")

geneSets$Stemness <- c("CK19", "HIF1A", "CD90", "CD44", "TCL",
                        "NOTCH1", "BMI1", "KLF4", "SPP1", "HEY1",
                        "MYC", "OCT4", "CD24", "CD117", "TCF3",
                        "CD133", "ABCG2", "CTNNB1", "NANOG", "SOX2",
                        "EPCAM")
####NE_signature####
geneSets$NE_signature=c("BEX1", "ASCL1", "INSM1", "CHGA", "TAGLN3", "KIF5C", "CRMP1", 
               "SCG3", "SYT4", "RTN1", "MYT1", "SYP", "KIF1A", "TMSB15A", "SYN1", 
               "SYT11", "RUNDC3A", "TFF3", "CHGB", "FAM57B", "SH3GL2", "BSN", 
               "SEZ6", "TMSB15B", "CELF3")
#NE TF
geneSets$A <- c("ASCL1", "NKX2-1", "NEUROG3", "ELF3", "ETS1", "GFI1", "SOX2", "TOX2", "INSM1", "ZMAT4")
geneSets$N <- c("MYT1L", "EBF3", "ISL1", "SOX1", "ZNF711", "FOXN4", "EBF1", "POU4F1", "LHX2", "NEUROD1")
geneSets$H <- c("HNF4A", "FOXA3", "FOXA2", "RFX6", "ETS2", "HOXB5", "ST18", "HNF4G", "XBP1", "HNF1A")
geneSets$P <- c("POU2F3", "SOX9", "GFI1B", "HOXC10", "EHF", "FOXI1", "TBX1", "TFAP2B", "HOXC11", "HOXC9")
geneSets$Y <- c("MSX2", "SP5", "FOXF2", "SOX14", "PRDM1", "ZNF595", "LEF1", "LHX1", "ZNF385B", "TCF7")

#NE gene
# AR 亚型
geneSets$AR <- c("AR", "NKX3-1", "KLK3", "CHRNA2", "NAP1L2")
# NEURO I 亚型
geneSets$NEURO_I <- c("CHGA", "SYP", "ACTL6B", "SNAP25", "INSM1", "CHRNB2", "SRRM4")
# NEURO II 亚型
geneSets$NEURO_II <- c("CELF3", "PCSK1", "SOX2", "POU3F2", "LMO3", "NKX2-1")
# SQU 亚型
geneSets$SQU <- c("KRT5", "KRT6A", "KRT6B", "FGFBP1")

####CELL CYCLE####
geneSets$Pfoliferating=c("TOP2A","MKI67","CCNA2","CCND1","CDK1")

####CAF####
geneSets$NF=c("CFD", "GSN", "GPX3", "SOD3", "CEBPD", "IGFBP6", "CLU", "CLEC3B", 
     "MT2A", "APOD", "PI16", "SLPI", "PLA2G2A", "MT1M", "MT1X")
geneSets$iCAF=c("CTHRC1", "IL24", "COL3A1", "COL1A1", "SPARC", "LUM", "ASPN",
       "CHI3L1", "COL1A2", "IGF1", "CXCL8", "CXCL3", "CCN1", "CXCL1", "IGFBP3")
geneSets$myCAF=c("POSTN", "MMP11", "CTHRC1", "MMP1", "COL1A1", "SPARC", "MFAP2", "SERPINH1",
        "COL3A1", "COL1A2", "THY1", "TAGLN", "TPM2", "SFRP4", "ACTA2")
geneSets$EPITHELIAL_TO_MESENCHYMAL_TRANSITION=c("COL1A1","VIM","TGFB1","DCN","LUM","COL3A1")

####Osteoclast####
geneSets$Osteoclast=c("ACP5", "CTSK", "MMP9",'CKB','CST3')
geneSets$GOBP_REGULATION_OF_BONE_RESORPTION=c("ADAM8", "BGLAP", "CALCA", "CARTPT", 
                                    "CD38", "CLDN18", "CSF1R", "CSK", "DCSTAMP", 
                                    "DEF8", "FSHB", "GPR137", "GPR137B", "HAMP", 
                                    "IAPP", "IL20RA", "IL6", "INPP5D", "INPP5D",
                                    "ITGB3", "LTBP3", "MC4R", "NF1", "P2RX7", 
                                    "PDK4", "PLEKHM1", "PLEKHM1", "PLEKHM1", 
                                    "PPARGC1B", "PRKCA", "S1PR1", "SIGLEC15", 
                                    "SPP1", "SRC", "SYK", "TF", "TFRC", "TMEM119",
                                    "TMEM64", "TNFAIP3", "TNFRSF11A", "TNFRSF11B", 
                                    "TNFSF11", "UBASH3B")
geneSets$GOBP_REGULATION_OF_BONE_REMODELING=c("ADAM8", "BGLAP", "CALCA", "CARTPT", 
                                              "CD38", "CLDN18", "CSF1R", "CSK", "DCSTAMP", 
                                              "DEF8", "FSHB", "GJA1", "GPR137", "GPR137B",
                                              "GREM1", "GREM1", "GREM1", "HAMP", "IAPP", 
                                              "IL20RA", "IL6", "INPP5D", "INPP5D", "ITGB3",
                                              "LEP", "LEPR", "LTBP3", "MC4R", "MDK", "NF1", 
                                              "P2RX7", "PDK4", "PLEKHM1", "PLEKHM1", "PLEKHM1",
                                              "PPARGC1B", "PRKCA", "S1PR1", "SFRP1", "SIGLEC15", 
                                              "SPP1", "SRC", "SUCO", "SYK", "SYT7", "TF", "TFRC", 
                                              "TMEM119", "TMEM64", "TNFAIP3", "TNFRSF11A",
                                              "TNFRSF11B", "TNFSF11", "UBASH3B")
geneSets$GOBP_REGULATION_OF_BONE_MINERALIZATION= c("ACTN3", "ACVR1", "ACVR2A",
                                                   "ACVR2B", "ADGRV1", "ADRB2", 
                                                   "AHSG", "ALOX5", "ALOX5", "ANKH", 
                                                   "ANO6", "ATP2B1", "ATRAID", "BCOR", 
                                                   "BGLAP", "BMP2", "BMP2K", "BMP4", "BMP6", 
                                                   "BMP7", "BMPR1A", "BMPR1B", "BMPR2", 
                                                   "CCL3", "CCL3", "CCL3", "CCN1", "CCR1",
                                                   "COMP", "CYP27B1", "DDR2", "ECM1", "ENPP1",
                                                   "FAM20C", "FAM20C", "FAM20C", "FAM20C",
                                                   "FBN2", "FGF23", "FZD9", "GATA1", "GJA1", 
                                                   "GPM6B", "GREM1", "GREM1", "GREM1", "HIF1A",
                                                   "IFITM5", "ISG15", "KL", "LTBP3", "LTF", 
                                                   "MATN1", "MEF2C", "MGP", "MIR208A", "NBR1",
                                                   "NELL1", "NOTUM", "OMD", "OSR1", "OSR2", "P2RX7",
                                                   "PHOSPHO1", "PKDCC", "PTH", "PTK2B", "PTN", "RFLNA", 
                                                   "RFLNB", "RFLNB", "S1PR1", "SGMS2", "SLC8A1", "SMAD3",
                                                   "SOX9", "SRGN", "STATH", "STATH", "TENT5A", "TFAP2A", 
                                                   "TGFB1", "TGFB3", "TMEM119", "TRPM4", "TWIST1", "TXLNG",
                                                   "WNT10B", "WNT4", "ZMPSTE24")


####TNK cell####
geneSets$cytotoxicity_genes <- c("GZMA", "GZMB", "GZMH", "GZMM", "GZMK", "GNLY", "PRF1", "CTSW")
geneSets$Exhaustion_genes <- c("CTLA4", "HAVCR2", "LAG3", "PDCD1", "TIGIT",'TNFRSF9','TOX','CXCL13')
geneSets$naive_genes <- c("LEF1", "SELL", "TCF7")
geneSets$resistant_genes <- c("RUNX3", "NR4A1", "CD69", "CXCR6", "NR4A3")
geneSets$costimulatory_genes <- c("ICOS", "CD226", "TNFRSF14", "TNFRSF25", "TNFRSF9", "CD28")


#MHC####
geneSets$classical_HLA = c("HLA-A", "HLA-B", "HLA-C")
geneSets$nonclassical_HLA = c("HLA-E", "HLA-F", "HLA-G")
geneSets$light_chain = "B2M"
geneSets$mica_micb = c("MICA", "MICB")
geneSets$immunoproteasome = c("PSMB8", "PSMB9")
geneSets$peptide_transport = c("TAP1", "TAP2")
geneSets$peptide_loading = c("TAPBP", "CALR", "PDIA3")
geneSets$eraap = c("ERAP1", "ERAP2")
geneSets$transcription_regulators = c("NLRC5", "IRF1", "IRF2", "STAT1", "JAK1", "JAK2")

####GOBP_ACTIVATION_OF_IMMUNE_RESPONSE
geneSets$Immune_Response=c("C1QA","C1QB","C1QC","HLA-DP1",'IL1B',"CCL3","CCL4","CCL5","CCL6","CSF1")
####inflammatory gene set####
geneSets$Inflammation <- c("CCL2", "CCL3", "CCL4", "CCL5", "CXCL10", "CXCL9", "IL1B", "IL6", "IL7", "IL15", "IL18")

####general stress gene set####
geneSets$stress_genes <- c("BAG3", "CALU", "DNAJB1", "DUSP1", "EGR1", "FOS", "FOSB", 
                          "HIF1A", "HSP90AA1", "HSP90AB1", "HSP90B1", "HSPA1A", "HSPA1B", 
                          "HSPA6", "HSPB1", "HSPH1", "IER2", "JUN", "JUNB", "NFKBIA", "NFKBIZ", 
                          "RGS2", "SLC2A3", "SOCS3", "UBC", "ZFAND2A", "ZFP36", "ZFP36L1")
####HLA
geneSets$HLA_dep_inhibitory_receptors <- c("KIR2DL1", "KIR2DL3", "KIR3DL1", "KIR3DL2", "LILRB1", "LAG3")
geneSets$HLA_indep_inhibitory_receptors <- c("PDCD1", "SIGLEC7", "CD300A", "CD96", "IL1RAPL1", "TIGIT", "HAVCR2")
geneSets$HLA_dep_activating_receptors <- c("KIR2DL4", "CD160", "KLRC2")
geneSets$HLA_indep_activating_receptors <- c("NCR3", "NCR1", "KLRRK1","CRTAM","FCGR3A")

####M1 M2 macro####
geneSets$M1 <-c("AK3", "ANGPT2", "APOL1", "APOL2", "APOL3", "APOL6", "ATF3", "BCL2A1", "BIRC3", "CCL15",
                "CCL17", "CCL19", "CCL20", "CCL22", "CCL5", "CCL8", "CCR7", "TNFRSF1B", "FCGR3A", "SIGLEC1",
                "FCGR2A", "CD80", "CD86", "CH13L2", "MT-CO2", "CSPG2", "CX3CL1", "CXCL10", "CXCL11", "CXCL13",
                "CXCL9", "ECGF1", "EDN1", "FAS", "FCGR1A", "FCGR1B", "GADD45G", "GBP1", "HESX1", "HLA-DPB1", "HSD11B1",
                "HSXIAPAF1", "IGFBP4", "IL12A", "IL12B", "IL15", "IL15RA", "IL1B", "IL23", "IL23A", "IL2RA", "IL6",
                "IL7R", "INDO", "INHBA", "NOS2", "IRF1", "MARCO", "OAS2", "OASL", "PBEF1", "PDGFA", "PFKP", "PLA1A",
                "PSMA2", "PSMB9", "PSME2", "PTX3", "SLC21A15", "SLC2A6", "SLC31A2", "SLC7A5")
geneSets$M2 <-c("ADK", "ALOX15", "ARF7", "ARG1", "CA2", "CCL12", "CCL13", "CCL14", "CCL18", "CCL2",
                "CCL23", "CCL26", "CCL3", "CCL4", "CCL6", "CCL7", "CCL9", "CD163", "CD1A", "CD1B",
                "CD200R", "CD204", "MSR1", "MRC1", "CD36", "CERK", "CHN2", "CLEC4A", "CLECSF13", "CTSC",
                "CTSD", "CXCR4", "DCL-1", "CD209", "CLEC7A", "EGR2", "F13A1", "FCER2", "FGL2", "FN1",
                "GAS7", "GPR86", "HEXB", "HNMT", "HMOX1", "HRH1", "HS3ST1", "HS3ST2", "IDO1", "IGF1",
                "IL10", "ILIRN", "IL27RA", "LIPA", "LTA4H", "LYVE1", "MAF", "MS4A4A", "MS4A6A", "P2RY14",
                "P2RY5", "PPARG", "SEPP1", "SLC21A9", "SLC38A6", "SLC4A7")
geneSets$ICB_Exposed_TAM=c("VSIG4", "CXCL9", "SIGLEC10", "FCGR1A", "TMIGD3", "NAPSB", "CXCL10", "CALHM6", "CD163",
                           "ASCL2", "CLEC12A", "SECTM1", "SLAMF8", "SCIMP", "CLEC4E", "PTAFR", "MNDA", "ADORA3", "FGL2", "HLA-DQB2",
                           "ADAMDEC1", "FBP1", "ANKRD22", "MARCO", "IGSF6", "HAMP")
geneSets$IFNg-stimulated_Monocyte-derived_Macrophage = c("CXCL9", "IDO1", "UBD", "CXCL10", "RARRES3", "FAM26F", "AIM2", "HAPLN3", "VAMP5", "IFITM1",
                                                         "Q5D1D6", "SECTM1", "ISG20", "SERPING1", "ANKRD22", "ETV7", "IFI27", "RSAD2", "STAT1", "TNFSF10",
                                                         "HLA-DOA", "IFI44L", "ASCL2", "APOL4", "CIITA", "GBP2", "HCAR3", "BATF2", "IL27", "XAF1", "TRIB3",
                                                         "CFB", "C1orf228", "IDO2", "LAP3", "HLA-DQB1", "LINC00256A", "ITGB7", "SLC6A9", "C1R", "WARS", "LAG3",
                                                         "CHAC1", "EPSTI1", "TMEM130", "CMPK2", "KCNJ10", "LYPD5", "GPBAR1", "APOL6", "ASPHD2", "LRRK2", "C5orf39",
                                                         "CTLA4", "LMNB1", "DDX60", "ADM2", "FAM20A", "MX1", "GIMAP7", "NLRP3", "P2RY8", "HLA-DPB1", "GIMAP5", "KLHDC7B")

geneSets$INTERFERON_GAMMA_RESPONSE=c("STAT1", "ISG15", "IFIT1", "MX1", "IFIT3", "IFI35", "IRF7", "IFIT2", "OAS2", "TAP1", "EIF2AK2", "RSAD2",
                                              "MX2", "IRF1", "OAS3", "TNFSF10", "IRF9", "CXCL10", "IFI44", "BST2", "XAF1", "SP110", "OASL", "PSMB8", "IFI44L", "IFITM3",
                                              "DDX60", "LGALS3BP", "GBP4", "IRF8", "PSMB9", "PML", "IFIH1", "UBE2L6", "IFI27", "ADAR", "LY6E", "STAT2", "CXCL9", "IL10RA",
                                              "PLA2G4A", "TRIM21", "USP18", "PTGS2", "EPSTI1", "C1S", "DDX58", "IL15", "NLRC5", "NMI", "IDO1", "PSMB10", "CXCL11",
                                              "ITGB7", "SAMHD1", "HERC6", "CMPK2", "SAMD9L", "RTP4", "PTPN2", "PARP14", "TNFAIP2", "IFITM2", "PLSCR1", "SOCS1", "CASP1",
                                              "ICAM1", "WARS", "PSME1", "ISG20", "IRF2", "TRIM14", "FCGR1A", "1-Mar", "SOCS3", "JAK2", "HLA-DMA", "PARP12", "TNFAIP6",
                                              "TRIM26", "VCAM1", "CD274", "CIITA", "NAMPT", "SELP", "GPR18", "FPR1", "HELZ2", "PSME2", "SERPING1", "CCL5", "RNF31",
                                              "SOD2", "TRIM25", "LAP3", "PSMA3", "AC124319.1", "PELI1", "CFB", "CD86", "TXNIP", "HLA-DQA1", "GCH1", "PNP", "CCL7",
                                              "PTPN6", "SPPL2A", "IL4R", "PNPT1", "DHX58", "BTG1", "CASP8", "IFI30", "CCL2", "FGL2", "CASP7", "SECTM1", "IL15RA",
                                              "CD40", "TRAFD1", "HLA-DRB1", "GBP6", "LCP2", "HLA-G", "MT2A", "RIPK1", "KLRK1", "UPP1", "PSMB2", "TDRD7", "HIF1A",
                                              "EIF4E3", "VAMP8", "PFKP", "CD38", "ZBP1", "BANK1", "TOR1B", "RBCK1", "PDE4B", "MVP", "IL7", "BPGM", "CMTR1", "AUTS2",
                                              "B2M", "RIPK2", "CD69", "MYD88", "PSMA2", "PIM1", "NOD1", "CFH", "TAPBP", "SLC25A28", "PTPN1", "TNFAIP3", "SSPN",
                                              "NUP93", "MTHFD2", "CDKN1A", "IRF4", "NFKB1", "BATF2", "HLA-B", "LATS2", "IRF5", "SLAMF7", "ISOC1", "P2RY14", "STAT3",
                                              "NCOA3", "HLA-A", "IL6", "GZMA", "IFNAR2", "CD74", "RAPGEF6", "CASP4", "FAS", "OGFR", "ARL4A", "SRI", "LYSMD2",
                                              "CSF2RB", "ST3GAL5", "C1R", "CASP3", "CMKLR1", "NFKBIA", "METTL7B", "ST8SIA4", "XCL1", "IL2RB", "VAMP5", "IL18BP",
                                              "ZNFX1", "ARID5B", "APOL6", "STAT4")
geneSets$GO_RESPONSE_TO_TYPE_I_INTERFERON=c(
  "IRF9", "ISG20", "OAS2", "IFI6", "IFNA7", "OAS3", "IFITM1", "IFIT3", "MX2", "IRF6",
  "IFNA10", "IRF4", "HLA-B", "IFITM3", "IRF8", "OASL", "MX1", "IRF3", "RNASEL", "BST2",
  "GBP2", "TYK2", "IFNA16", "IFNAR1", "IFIT1", "HLA-A", "IFNA17", "SHMT2", "OAS1", "IFNA21",
  "IFI27", "IFI35", "ADAR", "HLA-H", "XAF1", "IFNA1", "JAK1", "HLA-G", "IFNA2", "IFNA14",
  "HLA-F", "STAT1", "IRF5", "IRF7", "SP100", "HLA-E", "STAT2", "C19orf66", "IRF1", "RSAD2",
  "EGR1", "HLA-C", "IFNA13", "IFNB1", "IFIT2", "IFITM2", "IP6K2", "IFNA8", "IFNA5", "PSMB8",
  "TRIM56", "ISG15", "SAMHD1", "IFNAR2", "IFNA6", "IKBKE", "IFNA4", "IRF2"
)
geneSets$GO_ANTIGEN_PROCESSING_AND_PRESENTATION=c(
  "HLA-DQA2", "PSMF1", "PSMC2", "RACGAP1", "PSMD13", "CTSS", "RAB34", "RAB35", "SEC13", "RAB3C",
  "HLA-C", "CTSE", "CANX", "AZGP1", "CLEC4M", "HLA-DRB4", "PSMA1", "RAB10", "DCTN2", "KIF22",
  "CD1B", "PSMB9", "RILP", "DNM2", "PSMB4", "SAR1B", "PSMD9", "HLA-G", "HLA-DQB2", "PSMB5",
  "ACE", "PSMC4", "RAET1G", "HLA-H", "PSMD11", "ULBP2", "ICAM1", "CD1C", "SEC23A", "IFNG",
  "AP3D1", "KIF3C", "RAB7A", "AP2M1", "PSMC1", "FCER1G", "ULBP3", "HLA-DRB5", "IFI30", "PSMD3",
  "HLA-DPA1", "HFE", "PSMB2", "PSMD14", "HLA-F", "PSMD2", "RAB5B", "HLA-DRA", "MICA", "PSMB10",
  "BCAP31", "HLA-DPB1", "8-Mar", "ACTR1A", "MICB", "SEC24D", "CYBB", "DCTN3", "FCGR1A", "HLA-A",
  "SEC24C", "MR1", "NCF2", "AP3B1", "PSMA2", "CYBA", "PDIA3", "PSME3", "CD36", "DYNC2LI1",
  "RAB32", "CD1D", "DYNC1I2", "FCGRT", "HLA-DOA", "SH3GL2", "PSMB3", "ULBP1", "PSMD8", "KDM5D",
  "HLA-DMA", "AP1M1", "DYNC1I1", "TRAF6", "AP1S1", "B2M", "AP2A1", "DCTN1", "HLA-B", "FCGR1B",
  "CD8A", "RAET1E", "AP2A2", "RFTN1", "KIF23", "DYNLL2", "HLA-DQB1", "SEC31A", "AP1S2", "RAET1L",
  "ABCB4", "RAB33A", "SLC11A1", "PSMD12", "HLA-DOB", "CLTC", "LGMN", "HLA-DMB", "ITGAV", "ATG5",
  "DYNC2H1", "PSMD1", "ITGB5", "KIF3A", "KLC1", "DCTN5", "PSMB8", "HLA-DQA1", "PSME4", "PSMA6",
  "CALR", "SEC24B", "ABCB1", "RAB8B", "RAB3B", "KIF11", "CD1A", "SPTBN2", "PSMB7", "RAB4A",
  "AP1S3", "AP1G1", "CTSL2", "DCTN4", "CTSF", "CLTA", "CD74", "PSMD6", "NCF4", "KIF2A", "KIF2B",
  "RELB", "PSMB1", "CD207", "PSMA8", "ABCB9", "KLC2", "CTSL1", "CD1E", "AP2S1", "PSMB11", "ARF1",
  "PSMC6", "NCF1", "TAPBP", "DYNLL1", "HLA-DRB1", "CTSD", "DCTN6", "ERAP1"
)
geneSets$HALLMARK_COMPLEMENT=c(
  "C2", "C1S", "CFB", "C1R", "SERPINE1", "MMP14", "SERPING1", "CTSL", "F5", "MMP13",
  "F7", "CTSS", "LGMN", "PLG", "C1QA", "CASP1", "GZMA", "ADAM9", "CALM3", "C1QC",
  "TIMP1", "DPP4", "KLK1", "KLKB1", "CD59", "CR2", "MMP15", "LAP3", "SPOCK2", "F10",
  "CTSB", "SERPINA1", "CTSO", "CD40LG", "CBLB", "PDP1", "C4BPB", "PLEK", "GP9", "PLAUR",
  "C3", "F2", "CASP4", "STX4", "CTSC", "USP15", "CR1", "DUSP6", "SERPINB2", "GPD2",
  "CFH", "FN1", "CD36", "CA2", "PSMB9", "APOBEC3G", "FCN1", "GZMK", "PDGFB", "CLU",
  "CASP10", "LRP1", "CTSD", "S100A9", "WAS", "BRPF3", "PLAT", "CDA", "MT3", "CASP7",
  "PRSS36", "PFN1", "GZMB", "RNF4", "ZEB1", "CASP5", "IRF1", "CPQ", "CDK5R1", "ATOX1",
  "PIK3CA", "TMPRSS6", "CPM", "RCE1", "CALM1", "DOCK9", "KYNU", "RASGRP1", "USP14", "LCP2",
  "GP1BA", "KIF2A", "GNB4", "LCK", "OLR1", "PREP", "MSRB1", "LTA4H", "ZFPM2", "LYN",
  "ACTN2", "AC016586.1", "APOC1", "PRKCD", "ITGAM", "DGKH", "LTF", "MAFF", "KCNIP2", "PCLO",
  "DOCK10", "SH2B3", "RABIF", "SRC", "HPCAL4", "CD46", "PRDM4", "GNAI3", "C9", "PPP2CB",
  "IRF2", "FYN", "JAK2", "PLA2G4A", "PRCP", "USP8", "RHOG", "L3MBTL4", "LAMP2", "PIM1",
  "CXCL1", "F3", "GNAI2", "CASP9", "XPNPEP1", "PLSCR1", "IRF7", "CD55", "HSPA5", "GNB2",
  "DYRK2", "PLA2G7", "S100A12", "GRB2", "PHEX", "GNGT2", "DOCK4", "MMP12", "KCNIP3", "FDX1",
  "TIMP2", "MMP8", "FCER1G", "RBSN", "ANXA5", "CTSV", "GCA", "EHD1", "PRSS3", "COL4A2", "CSRP1",
  "PIK3R5", "SERPINC1", "ANG", "APOBEC3F", "GATA3", "DUSP5", "CASP3", "USP16", "CP", "PSEN1", "LIPA",
  "PCSK9", "DGKG", "GNG2", "ME1", "GMFB", "SCG3", "PPP4C", "CCL5", "CTSH", "F8", "APOA4", "IL6",
  "AKAP10", "ERAP2", "VCPIP1", "HSPA1A", "RAF1", "NOTCH4", "ADRA2B", "CEBPB", "HNF4A", "LGALS3", "TNFAIP3",
  "CDH13", "ITIH1", "TFPI2", "PIK3CG", "S100A13"
)
geneSets$KEGG_PROTEASOME=c(
  "PSMD11", "PSMD12", "PSMC1P4", "PSMD13", "PSMB11", "PSMA1", "PSMD4", "POMP", "PSMD6", "PSMD7",
  "PSMA5", "PSMD8", "PSMA4", "PSMA3", "PSMA2", "PSMF1", "IFNG", "PSME4", "PSME3", "PSMB10",
  "PSMB9", "PSMD2", "PSMD3", "PSMC6", "PSMD1", "PSMC4", "PSMB3", "PSMC5", "PSMD14", "PSMB2",
  "PSME1", "PSMC3", "PSMB5", "PSME2", "PSMB4", "SEM1", "PSMC1", "PSMB7", "PSMC2", "PSMB6",
  "PSMB8", "PSMA6", "PSMA7", "PSMB1", "PSMA8", "PSMA6P4"
)
geneSets$HALLMARK_IL6_JAK_STAT3_SIGNALING=c(
  "IL4R", "IL6ST", "STAT1", "IL1R1", "CSF2RB", "SOCS3", "STAT3", "OSMR", "IL2RG", "IFNGR1",
  "TYK2", "IL13RA1", "TLR2", "IFNGR2", "IL10RB", "IL6", "IL1R2", "IL3RA", "IFNAR1", "TNFRSF1A",
  "MYD88", "ACVR1B", "CSF3R", "ITGB3", "REG1A", "CXCL1", "A2M", "CSF2RA", "IL15RA", "IRF9",
  "PDGFC", "HAX1", "BAK1", "EBI3", "INHBE", "CRLF2", "TNFRSF1B", "CD14", "PTPN1", "PTPN2",
  "IL1B", "CSF1", "IL18R1", "TNF", "PF4", "CXCL13", "AC005840.1", "FAS", "IL17RA", "CXCL10",
  "IL9R", "STAM2", "TNFRSF12A", "STAT2", "HMOX1", "LEPR", "CBL", "CD9", "CXCL3", "TGFB1",
  "MAP3K8", "ITGA4", "CD38", "JUN", "SOCS1", "ACVRL1", "PIM1", "TNFRSF21", "PIK3R5", "GRB2",
  "IRF1", "DNTT", "CSF2", "IL2RA", "PTPN11", "IL12RB1", "CCR1", "CNTFR", "PLA2G2A", "CXCL9",
  "CD44", "IL7", "CXCL11", "CCL7", "LTB", "IL17RB", "CD36"
)
geneSets$GO_FC_RECEPTOR_SIGNALING_PATHWAY=c(
  "NFATC2", "PIK3R1", "PSMD1", "NRAS", "PSMB8", "VAV2", "BCL10", "PSMA6", "PSME4", "BAIAP2",
  "FCGR2A", "PLA2G6", "IGKC", "ACTR3", "PSMD12", "PLCG2", "MAP2K4", "MAPK1", "PLD2", "NCKAP1L",
  "HCK", "CLEC4D", "IGKV2-40", "MALT1", "TAB1", "PAK1", "GRAP2", "PSME1", "SRC", "PSMD5", "PSMD10",
  "ELMO1", "IGHG1", "TEC", "PSMB6", "MAP2K7", "LOC440786", "CRK", "PSMD7", "NCKAP1", "NCK1", "MYO10",
  "FBXW11", "FCER1A", "ABI1", "FOS", "PSMB7", "PRKCD", "SOS1", "PIK3CA", "RELA", "IGLC6", "CDC42",
  "PSMC3", "UBE2V1", "IGHV2-70", "IGKV1D-33", "PSMA4", "PPP3R1", "PDPK1", "PSME2", "IGHE", "PPAPDC1A",
  "PSMC5", "SHC1", "FGR", "WIPF3", "IGHV3-23", "PSMA7", "GAB2", "HSP90AB1", "PSMA5", "VAV1", "IGLC2",
  "CALM3", "PSMD4", "PSMA3", "PIK3R2", "PSMC6", "PIK3CB", "HRAS", "PSMB11", "UBE2N", "IGLC1", "NFATC3",
  "PSMD6", "PTK2", "MAP3K1", "SKP1", "TAB2", "PSMA8", "PSMB1", "UBB", "IGKV3D-20", "MAPK3", "NFKB1",
  "PSMB9", "ITK", "UBC", "MYO1C", "IGHG4", "CALM2", "PLCG1", "PSMB4", "IGLC3", "WASF2", "MS4A2",
  "RPS27A", "DOCK1", "PSMC2", "PSMF1", "IGKV4-1", "PSMD13", "IKBKB", "PRKCQ", "ARPC1A", "CHUK",
  "NFKBIA", "PSMA1", "WAS", "MAP3K7", "PSMC1", "CUL1", "FCER1G", "PPP3CB", "PIGR", "PSMD3", "PSMB2",
  "PSMD14", "PSMD2", "PSMB5", "MYO1G", "PSMD9", "PSMC4", "RAC1", "UBA52", "CALM1", "MAPK10", "FER",
  "PSMD11", "ACTG1", "MYH2", "WIPF1", "IKBKG", "PAK2", "FYN", "VAV3", "LIMK1", "UBE2D1", "UBE2D2",
  "PSME3", "PSMA2", "ABL1", "NR4A3", "PSMB10", "ELMO2", "WIPF2", "IGLC7", "CLEC4E", "BRK1", "LAT2",
  "FCGR3A", "IGLV7-43", "ACTR2", "NCKIPSD", "CD3G", "IGHG2", "CD247", "KRAS", "FCGR1A", "IGKV3-20",
  "PPP3CA", "BTRC", "TRAF6", "MAPK8", "IGKV1-5", "ARPC1B", "FCGR1B", "JUN", "ARPC5", "CYFIP2", "PRKCE",
  "ARPC3", "YES1", "IGKV3D-11", "NFATC1", "LAT", "HSP90AA1", "TAB3", "LYN", "IGHG3", "FCGRT", "ACTB",
  "PSMB3", "WASL", "BTK", "CYFIP1", "PSMD8", "CARD11", "KIT", "ARPC4", "SYK", "ARPC2", "GRB2", "LCP2",
  "MAPK9"
)





  
####LAMP3+ DC signature####
geneSets$LAMP3_DC <- c("LYZ", "CST3", "LAMP3", "FSCN1", "CCL19")

####NK cell signature####
geneSets$NK_cell <- c("NCR1", "NCR3", "KLRB1", "CD160", "PRF1")

####epithelial related####
###WOUND_HEALING
geneSets$WOUND_HEALING_SPREADING_OF_EPIDERMAL_CELLS=c("ADAM17", "C11ORF34", "COL5A1", "HBEGF", "ITGA5", "JUB", "MMP12", "MSX2", "SCNN1B", "WNT7A")
geneSets$a5_integrin=c(
  "EPHB2", "EFNB1", "MMP1B", "MMP9", "MMP13", "C5AR1", "CXCL2", "CXCL3", "CXCL4", "PLAU",
  "PLAUR", "PROCR", "CDSN", "FLRT2", "ITGA5", "ITGA6", "PCDH7", "PCDHB19", "PCDHGA1", "GJB6",
  "GJB2", "ELK3", "E2F7", "HMGA2", "FN1", "LAMA3", "LAMB3", "LAMC2", "CALD1", "FMNL2", "FSCN1",
  "MYH9", "MYO1B", "MYO5B", "TPM1", "TPM2", "TUBB2A", "TUBB3", "TUBB6", "NAV2", "EREG", "FGF18",
  "GPRC5A", "INHBA", "RAB31", "TGFA", "WNT5A"
)
geneSets$quiesence=c(
  "CCND3", "PDK1", "SMARCA2", "FOXO3", "PRDM5", "PTOV1", "ZBTB20", "PHF1", "CTDSP1", "THRA",
  "DICER1", "BCAS3", "GABARAPL1", "GLTSCR2", "ITM2A", "ZYX", "EPHX1", "CLSTN1", "GSTK1", "DDT",
  "NDRG2", "GRINA", "PIK3R1", "FYN", "CHKB", "PINK1", "DNAJB9", "CTSF", "CRIM1", "GABBR1", "BBS2",
  "IGF2R", "RNF167"
)
geneSets$keratinocyte_differentiation=c(
  "ABCA12", "ANXA1", "ASAH1", "BCL11B", "BCR", "CASP3", "CASP14", "CDH3", "CERS3", "CLIC4",
  "CNFN", "CYP26B1", "DNASE1L2", "DSG4", "DSP", "EPHA2", "EVPL", "EXPH5", "FLNB", "FOSL2",
  "FOXN1", "FOXN1", "GPRC5D", "HRNR", "IFT74", "IL1A", "INTU", "IRF6", "KAZN", "KDF1", "KRT2",
  "KRT6A", "KRT6B", "KRT10", "KRT16", "KRT17", "KRTAP6-5", "LATS1", "LATS2", "LOR", "MADCAM1",
  "MAP2K1", "OVOL1", "PALLD", "PAX6", "POU2F3", "POU3F1", "PPHLN1", "PPL", "PSAP", "PTGS1",
  "PTGS2", "RBPJ", "RE", "SAV1", "SCEL", "SFN", "SHARPIN", "SMARCA4", "SPRR1A", "SPRR1B",
  "SPRR2A1", "SPRR2B", "SPRR2D", "SPRR2E", "SPRR2F", "SPRR2H", "SPRR2I", "SPRR2K", "SPRR3",
  "SPRR4", "ST14", "STK4", "TFAP2A", "TFAP2C", "TGM1", "TGM3", "TMEM79", "TSG101", "TXNIP",
  "UBN1", "UGCG", "WNT16", "YAP1", "KRT1"
)
geneSets$Retaining_Cells=c(
  "VAMP1", "NCCRP1", "ASB17", "HES5", "ODAM", "PAQR8", "RAPGEF4", "JAKMIP2", "BIK", "ABCA5",
  "NPY4R", "NPR3", "NAGK", "VPREB1", "IGFBP3", "ATP4B", "PFKFB3", "CD86", "IGFBP3", "NPR3",
  "D12ERTD123E", "HEPACAM2", "MSH5", "ARFGAP3", "RAPGEF4", "SLC12A6", "PLA2G5", "RGS16", "DDIT4L",
  "FGD3", "KRBA1", "PLXNC1", "ATP1B2", "DIO2", "HRNR", "SERPINB12", "ARHGEF28", "GNAL", "GM12446",
  "DIO2", "EMCN", "CYB561A3", "MYBPHL", "SORBS1", "PADI3", "GRASP", "PRKCG", "RPAP2", "ITGAX",
  "ADAMTSL3")







####制作基因集####
generateCAF <- function() {
  CAFgeneset <- c("GOBP_WOUND_HEALING", "GOBP_INFLAMMATORY_RESPONSE", "GOBP_CHEMOKINE_PRODUCTION",
                  "GOBP_COMPLEMENT_ACTIVATION", "GOBP_COLLAGEN_BIOSYNTHETIC_PROCESS",
                  "GOBP_COLLAGEN_CATABOLIC_PROCESS","GOBP_COLLAGEN_METABOLIC_PROCESS",
                  "GOBP_RESPONSE_TO_INTERFERON_ALPHA", "GOBP_RESPONSE_TO_INTERFERON_BETA",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE","GOBP_EXTRACELLULAR_MATRIX_ASSEMBLY",
                  "GOBP_CELL_CYCLE","HALLMARK_MYOGENESIS","HALLMARK_ANGIOGENESIS",
                  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_G2M_CHECKPOINT")
  
  CAFgenesetsBP <- list()
  CAFgenesetsH <- list()
  # Retrieve BP gene sets
  for (gene in CAFgeneset) {
    bp <- msigdbr(species = "Homo sapiens",
                  category = "C5", # GO在C5
                  subcategory = "GO:BP") %>%
      dplyr::select(gs_name, gene_symbol) %>%
      dplyr::filter(gs_name == gene)
    CAFgenesetsBP[[gene]] <- bp$gene_symbol
  }
  CAFgenesetsBP=CAFgenesetsBP[lapply(CAFgenesetsBP, length) > 0]
  # Retrieve Hallmark gene sets
  for (gene in CAFgeneset) {
    bp <- msigdbr(species = "Homo sapiens",
                  category = "H") %>% 
      dplyr::select(gs_name, gene_symbol) %>%
      dplyr::filter(gs_name == gene)
    CAFgenesetsH[[gene]] <- bp$gene_symbol
  }
  CAFgenesetsH=CAFgenesetsH[lapply(CAFgenesetsH, length) > 0]
  # Combine the two lists
  geneSets <- c(CAFgenesetsBP, CAFgenesetsH)
  return(geneSets)}
CAF=generateCAF()







####保存读取genesets####
gene_list=CAF
filename="CAF.csv"
save_gene_list <- function(gene_list, filename) {
  # 找到最长的基因集长度
  max_length <- max(sapply(gene_list, length))
  
  # 填充较短的基因集
  gene_list_padded <- lapply(gene_list, function(genes) {
    c(genes, rep(NA, max_length - length(genes)))
  })
  
  # 转换为数据框
  gene_df <- data.frame(gene_list_padded)
  
  # 保存为 CSV 文件
  write.csv(gene_df, filename, row.names = FALSE)
}
load_gene_list <- function(filename) {
  # 从 CSV 文件读取数据
  gene_df <- read.csv(filename)
  
  # 转换回列表格式
  gene_list <- lapply(gene_df, function(genes) {
    # 删除 NA 值
    genes <- na.omit(genes)
    
    # 返回非 NA 的基因
    return(genes)
  })
  
  # 修正列表的名字
  names(gene_list) <- names(gene_df)
  
  return(gene_list)
}
save_gene_list(gene_list, filename)

# 从 CSV 文件读取 gene_list
geneSets <- load_gene_list(filename)
geneSets <- load_gene_list('CAF.csv')







