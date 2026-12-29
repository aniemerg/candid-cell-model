"""MAR01540. Reduce delta14 on dihydro-FF-MAS via the existing
SCAP-responsive TM7SF2 pool. MSMO1_HUMAN EC 1.14.18.9 supports
sequential oxidation on dimethyl and monomethyl delta8 sterols.
Keep side-chain-saturated intermediates distinct from Bloch pools
until the last carboxysterol enters l10_nsdhl. Per C29 diene to
zymostenol count two CO2, six O2, twelve reduced b5 equivalents,
two NAD+ and three NADPH. Compare SC5D supply versus competing
b5 consumption at fixed DHCR24. Assume low combined occupancy
across the two sterol series and matched kinetic scales.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_msmo1 as ms
from runs.contributions.l02_tm7sf2 import active
from runs.contributions.l06_dhcr24 import EarlyReduction, diene
from runs.contributions.l10_nsdhl import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SaturatedSideChainReduction(EarlyReduction):
    source = "O76062 MAR01540. Borrow 1/(U² T) TM7SF2 coefficient from the delta24 substrate."


class SaturatedSideChainOxidation(ms.MethylsterolOxidation):
    source = "PMID 21285510. Borrow T-MAS oxidation rates and six 1 U competition scales."


monoene, alcohol, aldehyde, first_acid, ketone, mono, hydroxy, formyl = states = tuple(
    cell.stock(cytosol, "er_dihydro_t_mas_" + label, U) for label in (
        "delta8", "hydroxymethyl", "formyl", "carboxyl", "c28_ketone",
        "c28_alcohol", "c28_hydroxymethyl", "c28_formyl",
    )
)
parts: tuple[Component, ...] = (
    SaturatedSideChainReduction(enzyme=active, substrate=diene, product=monoene,
                                donor=ms.nadph, spent=ms.nadp),
    SaturatedSideChainOxidation(enzyme=ms.active, methyl=monoene, alcohol=alcohol,
                                aldehyde=aldehyde, acid=first_acid, second_methyl=mono,
                                second_alcohol=hydroxy, second_aldehyde=formyl, second_acid=acid,
                                gas=ms.oxygen, red=ms.reduced, ox=ms.oxidized),
    ms.CarboxysterolRemoval(enzyme=ms.nsdhl, reductase=ms.hsd, substrate=first_acid,
                            ketone=ketone, product=mono, carbon=ms.gas, acceptor=ms.nad,
                            reduced=ms.nadh, donor=ms.nadph,
                            oxidized=ms.nadp).named("dihydro_mas_first_c4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
