"""O75607 NPM3. A limiting partner that takes NPM1 units out of
ribosome work.

PMID 15596447 (human cells): NPM3 interacts with nucleophosmin
B23/NPM1, and raising NPM3 inhibits ribosome biogenesis by slowing
pre-rRNA processing. PMID 22362753 (recombinant proteins): NPM3
does not form stable homo-oligomers, joins NPM1 in hetero-oligomers,
and those bind RNA more weakly while keeping histone chaperone
activity. Neither gives a rate or a unit stoichiometry.

The known complex is the NPM1 oligomer, held here as shuttling NPM1
functional units. One NPM3 joins one unit reversibly. The mixed unit
is treated as unable to make the RNA-dependent ribosomal contacts,
so it leaves the pool that protects RPS9, supports NMD3 passage of
large subunits and contacts SURF6 and DDX31. NPM3 supply therefore
sets how much NPM1 remains for those partners. Complete exclusion is
the limiting reading of 'weaker RNA binding'. Histone handling by
mixed units is not connected to a stock.

Hepatocytes hold 4.8e4 total NPM3 copies per cell (PMID 35579278,
estimated median of 3). That shows the protein is present outside
germ cells but sets no nucleolar free amount and is not mapped to
U. A small resting level of 0.05 U is assumed. One NPM3 per unit
is a counting choice, since unit size is not specified in the cell.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MixedOligomer(SkaPairing):
    source = (
        "Assumed. Unit encounter and a 5 T dwell for subunit "
        "exchange in an oligomer, longer than a 2 T surface contact. "
        "NPM3 is protected from loss while in a mixed unit."
    )


npm3 = cell.stock(nucleus, "nucleolar_free_npm3", U)
mixed = cell.stock(nucleus, "npm1_npm3_mixed_units", U)
parts: tuple[Component, ...] = (
    Access(pool=npm3).named("l02_npm3_access"),
    MixedOligomer(first=npm1, second=npm3, pair=mixed, off=0.2 / T).named("l02_npm1_npm3_mixing"),
    synthesis(npm3, 0.0025 * U / T, source="Assumed supply resting at 0.05 U free NPM3."),
    degradation(npm3, 0.05 / T, source="Assume a 20 T free lifetime, as for other free nucleolar factors."),
)
# Raise NPM3 supply at fixed NPM1 and compare protected RPS9, NMD3
# passage and SURF6 contacts. Count NPM1 units in mixed with the
# existing forms. Set the supply to zero to recover earlier runs.
start: dict[Stock, Quantity] = {npm3: 0.05 * U, mixed: 0 * U}
