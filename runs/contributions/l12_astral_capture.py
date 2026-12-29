"""R-HSA-375302. PMC6080938 distinguishes astral capture from
local microtubule assembly in human prometaphase. PMID 20427577
supports Spindly recruitment of kinetochore dynein. Isolate a
finite astral encounter route with an available plus-end pulse.
Retain implicit alternatives in l01_knl and CENP-E congression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif18a import end, polymer
from runs.contributions.l01_knl import kmn, attached
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AstralEncounter(Component):
    source = (
        "Assume one dynein joins a Spindly-competent corona with "
        "dynactin already present. Reserve one transiently accessible "
        "end during lateral capture, sampling excess lattice at 1 U "
        "half scale. Match KIF18A 1 T unit encounter and 2 T escape. "
        "Lump a productive motor step, end-on conversion and stripping "
        "at 1/T with unit ATP. Restore end availability for tracking."
    )
    unengaged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    lateral: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    abort = parameter(0.5 / T, nonnegative=True)
    advance = parameter(1 / (U * T), nonnegative=True)
    land = cycle(rate=capture * unengaged * motor * ends * lattice / (1 * U + lattice),
                 per_cycle=[move(1, unengaged, lateral), spend(1, motor), spend(1, ends)])
    leave = cycle(rate=abort * lateral,
                  per_cycle=[move(1, lateral, unengaged), form(1, motor), form(1, ends)])
    engage = cycle(rate=advance * lateral * atp,
                   per_cycle=[move(1, lateral, engaged), form(1, motor), form(1, scaffold),
                              form(1, ends), move(1, atp, adp), form(1, pi)], publish_extent=True)


lateral = cell.stock(cytosol, "astral_dynein_kmn_lateral", U)
parts: tuple[Component, ...] = (
    AstralEncounter(unengaged=kmn, motor=dynein, scaffold=dynactin, ends=end, lattice=polymer,
                    lateral=lateral, engaged=attached, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=lateral).named("astral_lateral_access"),
)
# Compare SKA capture and BICD2 delivery across astral end inputs.
# Lateral retains one KMN including KNL1, one dynactin, dynein and end.
start: dict[Stock, Quantity] = {lateral: 0 * U}
