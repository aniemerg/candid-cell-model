"""P68133 RHEA:13065. PMID 19233165, live cardiomyocyte imaging
of N-RAP and actin coassembly. Transfer transient scaffold occupancy
to a developing skeletal muscle pulse. Assume occupied N-RAP escapes
KLHL41 recruitment until release. Resolve one tracer actin per occupied
scaffold, without assigning whole fibril stoichiometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_klhl41 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyofibrilAssembly(Component):
    source = (
        "Start from a finite ADP-loaded monomer cohort. Assume 1/T "
        "ATP exchange and scaffold recruitment at unit partners, rapid "
        "incorporation with hydrolysis, and 2 T scaffold residence. "
        "Allow two free NRAP pool equivalents per T. Buffer water and Mg. "
        "Retain actin-bound ADP after release."
    )
    monomer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=exchange * monomer * atp,
                  per_cycle=[move(1, monomer, loaded), move(1, atp, adp)])
    assemble = cycle(rate=capture * loaded * scaffold,
                     per_cycle=[move(1, loaded, occupied), spend(1, scaffold), form(1, pi)],
                     publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, retained), form(1, scaffold)])


monomer, loaded, occupied, retained = (
    cell.stock(cytosol, name, U) for name in (
        "acta1_adp", "acta1_atp", "nrap_fibrillar_acta1_adp", "retained_acta1_adp",
    )
)
assembly = MyofibrilAssembly(monomer=monomer, loaded=loaded, scaffold=client, occupied=occupied,
                             retained=retained, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (assembly,)
# Count occupied with NRAP, all four ACTA1 states with bound adenylates.
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, loaded, occupied, retained)}
