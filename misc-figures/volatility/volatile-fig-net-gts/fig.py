from phylozoo import DirectedPhyNetwork
from phylozoo import SemiDirectedPhyNetwork
from phylozoo.viz import plot
from phylozoo.viz.sdnetwork import SDNetStyle
from os import chdir

chdir("src/model_expansion/checks/volatile-fig-net-gts")

net = DirectedPhyNetwork.load("net.enewick")
tres = [SemiDirectedPhyNetwork.load("gt" + str(i+1) + ".enewick") for i in range(5)]

gtstyle = SDNetStyle(
	label_rotation=0,
	label_offset=0.03,
	label_font_size=11
)

plot(net, layout='pz-dag', show=True)
plot(tres[0], show=True, style=gtstyle)
plot(tres[1], show=True, style=gtstyle)
plot(tres[2], show=True, style=gtstyle)
plot(tres[3], show=True, style=gtstyle)
plot(tres[4], show=True, style=gtstyle)
