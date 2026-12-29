"""B3GALT4 draws on Golgi UDP-Gal through a distinct GPI acceptor.

The R03 O96024 row 96186 annotation names GlcNAc, but its underlying
PMID 9582303 distinguishes beta3Gal-T4 activity on GalNAc from T2
activity on GlcNAc. Use the GalNAc specificity also seen in row 96192.
Human HEK293 glycan work (doi:10.1038/s41467-020-14678-2 Fig 3)
supports GPI-GalNAc side chains as a substrate. Assume a permissive lipid
environment. Input counts already modified GPI acceptor sites, separate
from the ER anchor assembly cohort. No direct consumption of terminal
GlcNAc or inference about ganglioside abundance.

Compare matched terminal GlcNAc inputs with and without a GPI-GalNAc
pulse. The existing B4GALT1 reaction competes for donor, changing the
terminal LacNAc supply for l12_b3gnt2. Each converted GPI site consumes
one donor and returns one UDP to the same Golgi pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l12_lactose import GalTransfer, gal
from runs.protein_turnover import degradation, synthesis

active = golgi_stock("active_b3galt4")
acceptor = golgi_stock("gpi_galnac")
product = golgi_stock("gpi_gal_galnac")
# Borrow the illustrative B4GALT1 transfer law, 1/T at unit inputs,
# to isolate competition for donor without claiming equal affinity.
addition = GalTransfer(
    active=active, donor=gal, acceptor=acceptor, product=product, released=udp,
).named("b3galt4_transfer")
supply = synthesis(active, 0.05 * U / T, source="Assume balanced arrival at 1 U Golgi enzyme.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative 20 T B4GALT1 lifetime.")
parts: tuple[Component, ...] = (addition, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, acceptor: 0 * U, product: 0 * U}
