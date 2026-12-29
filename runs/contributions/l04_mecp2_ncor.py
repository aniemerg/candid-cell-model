"""Site-bound MeCP2 holds the SMRT/NCoR-HDAC3 corepressor.

Reactome R-HSA-8986939 (release 99, nucleoplasm): MECP2 binds the
NCoR/SMRT complex. Lyst et al. 2013 (Nat Neurosci 16:898, PMID
23770565): the MeCP2 NCoR/SMRT interaction domain contacts TBL1X and
TBL1XR1, and Rett mutations there abolish the contact. Ebert et al.
2013 (Nature 499:341, PMID 23770587): activity-dependent Thr308
phosphorylation blocks NCoR binding and repression. Both are used
for direction. No affinity or rate is taken from them.

Model. MeCP2 already occupies the methylated BDNF promoter and other
maintained CpGs (l07_mecp2). Each occupied site can capture one
active SMRT-HDAC3 unit (l07_pp4, Ser424-phosphorylated). That unit
stands for the whole corepressor, with TBL1X, TBL1XR1 and NCOR1 or
NCOR2 implicit. While held, MeCP2 cannot leave its site, the unit is
shielded from PP4 as in l07_ncor2, and its H3K27 deacetylase activity
continues at the free-form value on the shared acetylated pool.

What limits. Corepressor is the scarce partner: its pulse is 0.1 U
scale against 1 U MeCP2 and up to 1 U occupied background CpGs. Each
held unit is withdrawn from the RARB2, NR3C1 and SLC2A4/HDAC4 routes
and from SMRT SUMO conjugation. At BDNF the longer MeCP2 residence
leaves less free promoter, so less BDNF message is templated. Sum
free + held (here and elsewhere) for SMRT-HDAC3, and occupied + held
for MeCP2-bound sites.

Assumed. At BDNF the SIN3A set of l07_mecp2_sin3a docks on the same
MeCP2-bound promoters, and one site holds one corepressor or the
other. The competent fraction is 1. Thr308 phosphorylation is
explicit in l04_mecp2_t308, which moves bound MeCP2 out of the pools
read here, so leave the fraction at 1 unless that route is off. Equal contact
values at both site types. Measured context, not mapped to T or U:
hepatocyte TBL1XR1 6.6e4 copies per cell (Niu et al. 2022, PMID
35579278, EV2 Tab3 row 8813) and half-lives of 28 and 29 h against
120 and 136 h for MeCP2 (Mathieson et al. 2018, PMID 29449567, Data 2
rows 4799 and 2605). No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l07_mecp2 as m, l07_pp4 as pp
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class MethylCorepression(Component):
    source = (
        "R-HSA-8986939, PMID 23770565, PMID 23770587. One corepressor "
        "unit per MeCP2-occupied site. Borrow the 1/(U T) capture and "
        "2 T residence l07_ncor2 uses for the same unit at RARB2. "
        "Held enzyme keeps the l07_pp4 H3K27 activity and is retained."
    )
    reader: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    competent = parameter(1, within=(0, 1))
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(
        rate=competent * association * reader * free,
        per_cycle=[spend(1, reader), spend(1, free), form(1, held)], publish_extent=True,
    )
    detach = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, reader), form(1, free)],
    )
    erase = flow(
        source=substrate, target=product, rate=pp.pulse.activity * held * substrate,
        publish_total=True,
    )


at_bdnf, at_cpg = held = tuple(cell.stock(nucleus, key, U) for key in (
    "bdnf_mecp2_smrt_hdac3", "other_cpg_mecp2_smrt_hdac3",
))
# The occupied sites take their sharing policy in l07_mecp2, their
# owner. SMRT-HDAC3 has its policy in l10_nr3c1.
parts: tuple[Component, ...] = tuple(
    MethylCorepression(reader=reader, free=pp.hdac3_p, held=state, substrate=acetylated,
                       product=unmarked).named(f"l04_mecp2_ncor_{label}")
    for label, reader, state in (("bdnf", m.repressed, at_bdnf), ("cpg", m.occupied, at_cpg))
)
start: dict[Stock, Quantity] = {s: 0 * U for s in held}
