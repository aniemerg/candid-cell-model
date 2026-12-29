"""At matched ASNS supply compare maturation on/off. Unlike
cooperative ASPG, processed ASRGL1 starts with a linear low-Asn
response and can divert NARS1 substrate to CAD. One Asn supplies
one Asp and one ammonium. Count precursor and processed sites together.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_aspg import asn, asp
from runs.contributions.l08_slc12a9 import released
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AsrglMaturation(Component):
    source = (
        "Human-GEM MAR04172. Human ASRGL1 autocleavage and L-Asn "
        "activity PMC2782781, Q7L266 Km 3.4 mM with l01_aspg scale "
        "1 mM/U. Count one processed site per precursor. Assume 5 T "
        "mean maturation, 1/T site turnover like ASPG, buffered water "
        "and protons and no competing beta-aspartyl peptides."
    )
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    processing = parameter(0.2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(3.4 * U, within=(0.001, 1000))
    cleave = flow(source=precursor, target=mature, rate=processing * precursor)
    hydrolyze = cycle(
        rate=turnover * mature * substrate / (km + substrate),
        per_cycle=[move(1, substrate, acid), form(1, nitrogen)], publish_extent=True,
    )


precursor = cell.stock(cytosol, "uncleaved_asrgl1", U)
active = cell.stock(cytosol, "processed_asrgl1_sites", U)
route = AsrglMaturation(precursor=precursor, mature=active, substrate=asn, acid=asp, nitrogen=released)
parts: tuple[Component, ...] = (
    route, Access(pool=precursor).named("asrgl1_precursor_access"),
    synthesis(precursor, 0.05 * U / T, source="Assume supply balances 1 U combined cohort."),
    *(degradation(site, 0.05 / T, source="Assume 20 T lifetime independent of processing.")
      for site in (precursor, active)),
)
start: dict[Stock, Quantity] = {precursor: 1 * U, active: 0 * U}
