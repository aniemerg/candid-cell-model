"""Importin-8 binds loaded AGO2 in the cytosol.

Reactome R-HSA-5578712 (release 99, cytosol): IPO8 + AGO2:miRNA ->
IPO8:AGO2:miRNA. Weinmann et al. 2009 (Cell 136:496, PMID 19167051),
HeLa cells: Imp8 interacts with Ago proteins, is required for the
recruitment of Ago complexes to a large set of Ago2-associated target
mRNAs and for efficient silencing, and its knockdown lowers the
nuclear Ago2 pool. Gagnon et al. 2014 (Cell Rep 6:211, PMID
24388755): miRNA-bound Ago2 is present in human nuclei. The abstracts
give no affinity, stoichiometry or fold change.

Model. A new cytosolic IPO8 stock, supplied and lost here and nowhere
else, pairs reversibly with the miR-26-loaded AGO2 of l05_ago2, the
loaded pool that has a followed target. While paired, the complex
inactivates the CDC6 message (l04_cdc6) with twice the unpaired
coefficient, the cytosolic recruitment role. The unpaired term of
l05_ago2 is unchanged and absorbs carrier-independent targets. The
pair is the cargo for nuclear import (R-HSA-5578744, l04_ipo8_import).

What changes. Supplying the miR-26 cohort now splits loaded AGO2
between a free and an IPO8-paired state. More IPO8 raises the paired
share and CDC6 message inactivation, and withdraws loaded AGO2 from
guide turnover and from the PTEN, ARL4C and ABCA1 family captures of
l06_vapa for each residence. With no guide, the default, IPO8 stays
free and nothing else moves. Sum ago2_mir26 + ipo8_ago2_mir26 for
loaded AGO2 and free_ipo8 + ipo8_ago2_mir26 for IPO8.

Assumed. One IPO8 per loaded AGO2, 1/(U T) contact and 2 T
residence. The twofold silencing weight is a direction from PMID
19167051, not a measured ratio. IPO8 is held near 1 U by a balanced
0.1 U/T supply and 0.1/T loss of the free form, the values l05_ago2
uses for AGO2, absorbing translation, folding and all unmodelled
IPO8 cargo. Other loaded guides and AGO1, 3 and 4 are not paired
here: unknown, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_cdc6 import inactive, message
from runs.contributions.l05_ago2 import loaded
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ipo8Pairing(NucleosomeContact):
    source = (
        "R-HSA-5578712; PMID 19167051: Imp8 interacts with Ago proteins. "
        "Assume a 1:1 pair with loaded AGO2, 1/(U T) contact and 2 T "
        "residence. No measured affinity."
    )


class RecruitedSilencing(Component):
    source = (
        "PMID 19167051: Imp8 is required for Ago2 recruitment to many "
        "target mRNAs and efficient silencing. Assume the paired "
        "complex inactivates message at 0.5/(U T), twice the unpaired "
        "0.25/(U T) of l05_ago2. Direction measured, ratio assumed."
    )
    pair: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    repression = parameter(0.5 / (U * T), nonnegative=True)
    silence = flow(source=message, target=inactive, rate=repression * pair * message,
                   publish_total=True)


ipo8 = cell.stock(cytosol, "free_ipo8", U)
pair = cell.stock(cytosol, "ipo8_ago2_mir26", U)
parts: tuple[Component, ...] = (
    Ipo8Pairing(reader=ipo8, free=loaded, bound=pair).named("l04_ipo8_ago2_mir26_pairing"),
    RecruitedSilencing(pair=pair, message=message, inactive=inactive).named("l04_ipo8_cdc6_silencing"),
    synthesis(ipo8, 0.1 * U / T, source="Assume balanced supply at 1 U free IPO8, as for AGO2 in l05_ago2."),
    degradation(ipo8, 0.1 / T, source="Assume a 10 T lifetime of free IPO8. Paired IPO8 is exempt."),
    # Pairing and loss both draw free IPO8, owned here. Loaded AGO2 and
    # the CDC6 message keep their policies in l06_vapa and l05_ago2.
    Access(pool=ipo8).named("l04_free_ipo8_access"),
    # Release here and nuclear passage (l04_ipo8_import) both draw the pair.
    Access(pool=pair).named("l04_ipo8_ago2_mir26_access"),
)
start: dict[Stock, Quantity] = {ipo8: 1 * U, pair: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ipo8 = measured_lifetime("IPO8", ipo8)
parts = life_ipo8.renew(parts)
start.update(life_ipo8.start)
