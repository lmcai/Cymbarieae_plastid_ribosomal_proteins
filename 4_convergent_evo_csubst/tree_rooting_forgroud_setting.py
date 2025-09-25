import sys
import ete3
from ete3 import Tree, NodeStyle

###########
#tree rerooting for csubst
t=Tree(sys.argv[1])
sp=[node.name for node in t]
out_sp=list(set(['Erythranthe_lutea','Paulownia_elongata','Paulownia_catalpifolia','Pedicularis_longiflora','Cymbaria_daurica','Monochasma_Sheareri','Rehmannia_henryi','Triaenophora_shennongjiaensis']) & set(sp))
try:
	root=t.get_common_ancestor(out_sp)
	t.set_outgroup(root)
except ete3.coretype.tree.TreeError:
	t.set_outgroup(t.get_midpoint_outgroup())
	root=t.get_common_ancestor(out_sp)
	t.set_outgroup(root)

t.write(format=1,outfile=sys.argv[1].split('.')[0]+'.rooted.tre')

###########
#foreground definition for csubst

cymbarineae = list(set(['Siphonostegia_chinensis','Schwalbea_americana','Monochasma_Sheareri','Cymbaria_mongolica','Cymbaria_daurica']) & set(sp))
cymbarineae_node = t.get_common_ancestor(cymbarineae)

legume_prefixes = [
    "Sweetia_fruticosa",
    "Vatairea_guianensis",
    "Andira",
    "Harleyodendron_unifoliolatum",
    "Ormosia_bahiensis",
    "Platycyamus_regnellii",
    "Holocalyx_balansae",
    "Hymenolobium",
    "Dalbergia",
    "Zornia"
]

legume_rep = [s for s in sp if s.startswith(tuple(legume_prefixes))]
legume_node = t.get_common_ancestor(legume_rep)
legume = [node.name for node in legume_node]
#remove mixed-in outgroups due to phylogenetic uncertainty
remove_prefixes = ("Myroxylon", "Myrocarpus", "Myrospermum", "Amburana", "Dipteryx", "Ateleia", "Trischidium","Cercis", "Parkinsonia")
legume = [s for s in legume if not s.startswith(remove_prefixes)]


geranium = list(set(['H_bilobata','E_gruinum','E_chrysanthum','E_cheilantifolium','E_tirfolium','E_texanum','C_macrophylla','G_maderense','G_incanum','G_phaeum','M_marlothii','M_emarginata','P_myrrhifolium','P_tetragonum','P_hortorum','P_transvaalense','P_citronellum','P_fulgidum','P_echinatum','P_nanum','P_cotyledonis','P_australe','P_dichondriofolium','P_incrassatum','P_extipulatum']) & set(sp))
geranium_node = t.get_common_ancestor(geranium)

out=open(sys.argv[1].split('.')[0]+'.foregound.txt','w')
for i in cymbarineae:
	d=out.write('1\t'+i+'\n')

for i in legume:
	d=out.write('2\t'+i+'\n')

for i in geranium:
	d=out.write('3\t'+i+'\n')

##########################
#generate a color coded pdf for manual inspection
def color_clade_branches(node, color, branch_width=2.5):
    for n in node.traverse():
        ns = NodeStyle()
        ns["vt_line_color"] = color
        ns["hz_line_color"] = color
        ns["vt_line_width"] = 1
        ns["hz_line_width"] = 1
        ns["size"] = 0
        n.set_style(ns)

color_clade_branches(legume_node, "green")
color_clade_branches(cymbarineae_node, "red")
color_clade_branches(geranium_node, "blue")

# render to PDF (Cairo backend)
t.render(sys.argv[1].split('.')[0]+".colored_tree.pdf", w=1200, units="px", dpi=300)