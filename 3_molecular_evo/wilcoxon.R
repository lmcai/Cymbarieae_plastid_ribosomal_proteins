x=read.csv('Nuclear DN, DS, Omega.csv')
ingroup = x[grepl("^(Monochasma|Cymbaria)", x$species), ]
control = x[!grepl("^(Monochasma|Cymbaria|AT|Glyma)", x$species), ]
ingroup=ingroup[ingroup$dS<5,]
control = control[control$dS<5,]

NuCyRP_dN_p=wilcox.test(ingroup$dN[ingroup$functional_group=='NuCyRP'], control$dN[control$functional_group=='NuCyRP'],)$p.value
NuCyRP_dS_p=wilcox.test(ingroup$dS[ingroup$functional_group=='NuCyRP'], control$dS[control$functional_group=='NuCyRP'],)$p.value
NuCyRP_omega_p=wilcox.test(ingroup$omega[ingroup$functional_group=='NuCyRP'], control$omega[control$functional_group=='NuCyRP'],)$p.value
NuCpOT_omega_p=wilcox.test(ingroup$omega[ingroup$functional_group=='NuCpOT'], control$omega[control$functional_group=='NuCpOT'],)$p.value
NuCpOT_dS_p=wilcox.test(ingroup$dS[ingroup$functional_group=='NuCpOT'], control$dS[control$functional_group=='NuCpOT'],)$p.value
NuCpOT_dN_p=wilcox.test(ingroup$dN[ingroup$functional_group=='NuCpOT'], control$dN[control$functional_group=='NuCpOT'],)$p.value
NuCpRP_dN_p=wilcox.test(ingroup$dN[ingroup$functional_group=='NuCpRP'], control$dN[control$functional_group=='NuCpRP'],)$p.value
NuCpRP_dS_p=wilcox.test(ingroup$dS[ingroup$functional_group=='NuCpRP'], control$dS[control$functional_group=='NuCpRP'],)$p.value
NuCpRP_omega_p=wilcox.test(ingroup$omega[ingroup$functional_group=='NuCpRP'], control$omega[control$functional_group=='NuCpRP'],)$p.value

##########plastid
df_wide <- read_csv(
	"Plastid_dN.csv",
	na = "n/a" # This is the crucial fix: tells R to treat "n/a" as NA
)
df_long <- df_wide %>%
  pivot_longer(
    # The backticks `` around 'Gene category' are necessary because of the space
    cols = -c(`Gene category`, gene_name), 
    names_to = "species_names",
    values_to = "value"
  )

ingroup = df_long[grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
control= df_long[!grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
CpPS_dN_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Photosystem'], control$value[control$`Gene category`=='Photosystem'],)$p.value
CpRP_dN_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Ribosomal'], control$value[control$`Gene category`=='Ribosomal'],)$p.value

#######
df_wide <- read_csv(
	"Plastid_dS.csv",
	na = "n/a" # This is the crucial fix: tells R to treat "n/a" as NA
)
df_long <- df_wide %>%
  pivot_longer(
    # The backticks `` around 'Gene category' are necessary because of the space
    cols = -c(`Gene category`, gene_name), 
    names_to = "species_names",
    values_to = "value"
  )

ingroup = df_long[grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
control= df_long[!grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
CpPS_dS_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Photosystem'], control$value[control$`Gene category`=='Photosystem'],)$p.value
CpRP_dS_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Ribosomal'], control$value[control$`Gene category`=='Ribosomal'],)$p.value

#######
df_wide <- read_csv(
	"Plastid_omega.csv",
	na = "n/a" # This is the crucial fix: tells R to treat "n/a" as NA
)
df_long <- df_wide %>%
  pivot_longer(
    # The backticks `` around 'Gene category' are necessary because of the space
    cols = -c(`Gene category`, gene_name), 
    names_to = "species_names",
    values_to = "value"
  )

ingroup = df_long[grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
control= df_long[!grepl("^(cymbaria_daurica|cymbaria_mongolica|monochasma_sheareri|siphonostegia_chinensis|schwalbea_americana)", df_long$species_names), ]
CpPS_omega_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Photosystem'], control$value[control$`Gene category`=='Photosystem'],)$p.value
CpRP_omega_p=wilcox.test(ingroup$value[ingroup$`Gene category`=='Ribosomal'], control$value[control$`Gene category`=='Ribosomal'],)$p.value

p=c(NuCyRP_dN_p,NuCyRP_dS_p,NuCyRP_omega_p,NuCpOT_dN_p,NuCpOT_dS_p,NuCpOT_omega_p,NuCpRP_dN_p,NuCpRP_dS_p,NuCpRP_omega_p,CpPS_dN_p,CpPS_dS_p,CpPS_omega_p,CpRP_dN_p,CpRP_dS_p,CpRP_omega_p)
p.adjust(p,method='fdr')