"""Nuclear salvage for the existing SIRT1 NAD cohort.

R03 P43490 rows 271569 (ISS, RHEA:16149) and 271593 (EXP, nucleus).
PMID 19478080 supports NAMPT and NMNAT1 involvement in SIRT1 regulation
in MCF-7 cells. Assume access to the same H4 cohort. Each salvage round
moves the adenylyl group of a second ATP into NAD, retained after SIRT1
turnover in acetyl-ADP-ribose. Count NAD, nicotinamide and NMN together
for the nicotinamide balance. Pool nucleotide and phosphate exchange with
cytosol. Ignore proton, water and magnesium bookkeeping.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_sirt1 import nad, nicotinamide
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearSalvage(Component):
    source = (
        "PMC2657875 Fig 8B, recombinant human NAMPT: ATP coupling varies, "
        "about 1.1 ADP per NMN at 2.5 mM ATP. Approximate by one hydrolysis "
        "per productive event in the ATP-assisted regime. Omit uncoupled "
        "and ATP-independent activity. NMNAT1 uses one further ATP per NAD. "
        "Assume each forward reaction matches SIRT1 turnover at unit stocks "
        "(0.5 U/T), with negligible reverse flux over the pulse."
    )
    nampt: Stock = reads_amount(U)
    nmnat: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    prpp: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    salvage = parameter(0.5 / (U * U * U * T), nonnegative=True)
    activation = parameter(0.5 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # NMNAT1 Q9HAN9, human apparent Km 40 uM for ATP, PMID 16118205, 17402747.
    # Assume 1000 micromolar per U for atp. Retain the original low-substrate slope.
    apparent_nmnat1_atp = parameter(0.04 * U, within=(1e-8, 100000))
    recover = cycle(
        rate=salvage * nampt * nam * prpp * atp,
        per_cycle=[spend(1, nam), spend(1, prpp), spend(1, atp), form(1, nmn),
                   form(1, ppi), form(1, adp), form(1, phosphate)], publish_extent=True,
    )
    restore = cycle(
        rate=(activation * nmnat * nmn * atp)
                 * apparent_nmnat1_atp / (apparent_nmnat1_atp + atp),
        per_cycle=[spend(1, nmn), spend(1, atp), form(1, nad), form(1, ppi)],
        publish_extent=True,
    )


nampt = cell.stock(nucleus, "active_nampt", U)
nmnat = cell.stock(nucleus, "active_nmnat1", U)
prpp = cell.stock(nucleus, "prpp", U)
nmn = cell.stock(nucleus, "nmn", U)
salvage = NuclearSalvage(
    nampt=nampt, nmnat=nmnat, nam=nicotinamide, prpp=prpp, nmn=nmn, nad=nad,
    atp=atp_c, adp=adp_c, phosphate=phosphate_c, ppi=ppi,
)
parts: tuple[Component, ...] = (salvage,) + tuple(
    rule for enzyme in (nampt, nmnat) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume nuclear delivery replaces loss at 1 U."),
        degradation(enzyme, 0.1 / T, source="Assume mean active lifetime of 10 T."),
    )
)
# Supply finite PRPP to enable recycling. Keep the closed reference pulse.
start: dict[Stock, Quantity] = {nampt: 1 * U, nmnat: 1 * U, prpp: 0 * U, nmn: 0 * U}
