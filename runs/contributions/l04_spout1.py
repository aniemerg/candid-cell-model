"""Share SAM across two labels on distinct regions of a Pol I precursor.

Q5T280 GO:0070042 and fly/human SPOUT1 experiments (PMID 39671501)
motivate a single N3 methyl group on 28S. Use the unresolved large-subunit
region in pre-A1 particles as an assumed early opportunity, without
claiming timing from mature ribosomes. Reuse the one-site bookkeeping
from FBLL1 for this separate site. Labels accumulate past cleavage even
when the large and small subunit regions subsequently separate.

At 0.25 U active SPOUT1 and 4 U SAM the nominal marking hazard matches
the illustrative 1/T cleavage rate before competition. Choose enzyme
replacement on the same slow timescale as other nucleolar factors.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_fbll1 as labels, l05_processome as ssu, l07_kmt2a as pool
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class UridineLabel(labels.BoxCDLabel):
    source = "Q5T280. Standalone SPOUT1 acting on a 28S site without box C/D guidance."


active = cell.stock(nucleus, "active_spout1", U)
before = cell.stock(nucleus, "pre_a1_m3u", U)
after = cell.stock(nucleus, "m3u_past_a1", U)
label = UridineLabel(
    enzyme=active, total=ssu.pre, before=before, after=after, sam=pool.sam, sah=pool.sah,
)
parts: tuple[Component, ...] = (
    label,
    synthesis(active, 0.025 * U / T, source="Effective nuclear SPOUT1 delivery."),
    degradation(active, 0.1 / T, source="Assumed SPOUT1 retirement."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, before: 0 * U, after: 0 * U}
