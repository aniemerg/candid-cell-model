"""Q6FI81 CIAPIN1 with Q9UHB4 NDOR1: where the electrons go.

Complex Portal CPX-26562 (human table line 1903, ECO:0000353): one
CIAPIN1 and one NDOR1 with FAD, FMN, [2Fe-2S] and [4Fe-4S] of
unresolved copy number. PMID 27519415 human cells, R-HSA-2564805,
R-HSA-2564804. l06_ndor1 already passes NADPH electrons to loaded
CIAPIN1 with saturable binding and stops there. This file adds the use
of that electron. Two reduced CIAPIN1 fuse the two [2Fe-2S] units of
one GLRX3:BOLA2 donor into one [4Fe-4S] on the NUBP1:NUBP2 scaffold,
returning CIAPIN1 to its loaded oxidized form.

Support is by pathway. Yeast Tah18:Dre2 is required for cluster
assembly on Cfd1:Nbp35 (Netz et al., Nat Chem Biol 2010), and human
GLRX3 passes [2Fe-2S] to NUBP1 where [4Fe-4S] forms in vitro with a
chemical reductant (Camponeschi et al., J Am Chem Soc 2020). That
anamorsin is the reductant of this exact step in human cells is
assumed. The stoichiometry is the cluster chemistry,
2 [2Fe-2S]2+ + 2 e- = [4Fe-4S]2+.

The competing draw is on the donor. l12_bola2 spends the same loaded
GLRX3:BOLA2 to mature apo CIAPIN1, so each donor either makes one more
electron carrier or one cluster. The product is the deliverable
cytosolic cluster pool that l05_cdkal1 loads onto CDKAL1, which
reaches lysyl-tRNA modification. NADPH is debited once, in l06_ndor1.
No abundance or half-life estimate was supplied for either subunit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_cdkal1 import donor as clusters
from runs.contributions.l06_ndor1 import reduced
from runs.contributions.l12_bola2 import discharged, donor, holo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReductiveCoupling(Component):
    source = (
        "Assumed. 1 U/T clusters at unit scaffold, donor and reduced "
        "CIAPIN1, the common unit scale of l12_bola2 maturation. Linear "
        "in each in the dilute regime. Two electrons and one donor per "
        "cluster. Iron and sulfide are conserved between donor and "
        "product. Absorbs scaffold loading, cluster release and CIAO1 "
        "targeting. The scaffold is read and retained."
    )
    scaffold: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    couple = cycle(
        rate=activity * scaffold * donor * reduced,
        per_cycle=[move(1, donor, discharged), move(2, reduced, oxidized), form(1, product)],
        publish_extent=True,
    )


scaffold = cell.stock(cytosol, "active_nubp1_nubp2", U)
parts: tuple[Component, ...] = (
    ReductiveCoupling(scaffold=scaffold, donor=donor, discharged=discharged, reduced=reduced,
                      oxidized=holo, product=clusters).named("l03_cia_reductive_coupling"),
    # Assumed unit balance. Absorbs translation, ATP loading and
    # heterotetramer assembly. No Translation makes either NUBP.
    synthesis(scaffold, 0.05 * U / T, source="Assume balanced delivery at 1 U assembled scaffold."),
    degradation(scaffold, 0.05 / T, source="Borrow the 20 T lifetime used for NDOR1."),
)
# Illustrative. With a CIAPIN1 message pulse and fixed donor, switch
# NDOR1 off and compare deliverable clusters and active CDKAL1. Reduced
# plus loaded CIAPIN1 is conserved here. Each cluster costs one NADPH
# upstream and one loaded donor that apo CIAPIN1 could have used.
start: dict[Stock, Quantity] = {scaffold: 1 * U}

parts = (*parts, *shared_draws(scaffold))
