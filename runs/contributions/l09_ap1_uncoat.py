"""R-HSA-432688, PMID 8524399 and PMID 16155256. Use GAK
as the auxilin family partner of HSPA8. Follow the event's
52 AP1 cargo units per 48 triskelia as illustrative composition.
Account one receptor-bearing membrane unit and one hydrolase per
loaded unit. Stop after uncoating into the sorted cohort before
l08_vti1b transit. Compare GAK occupancy with the EPN3 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ap1_vamp4 import bound, arrestin, adaptor
from runs.contributions.l09_nagpa import monoester
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import inactive
from runs.contributions.l11_gak import active, hspa8, atp_c, adp_c, phosphate_c, lattice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ap1Release(Component):
    source = (
        "Assume unit lattice gives 1 T mean packaging, one ARF "
        "hydrolysis per departing AP1, rapid scission. Match EPN3 "
        "recruitment per carrier. Assume one HSPA8 ATP per triskelion "
        "via repeated turnover in 1 T at unit ATP, water buffered."
    )
    loaded: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    arf_gdp: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    gak: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ap1: Stock = reads_amount(U)
    arrb: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    assembly = parameter(1 / (52 * U * T), nonnegative=True)
    binding = parameter(2 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bud = cycle(rate=assembly * loaded * coat,
                per_cycle=[spend(52, loaded), spend(48, coat), form(1, vesicle),
                           form(52, arf_gdp), form(52, pi)])
    recruit = cycle(rate=binding * gak * hsc * vesicle,
                    per_cycle=[move(1, vesicle, engaged), spend(1, gak), spend(1, hsc)])
    uncoat = cycle(rate=release * engaged * atp,
                   per_cycle=[spend(1, engaged), form(1, gak), form(1, hsc), move(48, atp, adp),
                              form(48, pi), form(48, coat), form(52, ap1), form(52, arrb),
                              form(52, receptor), form(52, snare), form(52, cargo)],
                   publish_extent=True)


vesicle, engaged, mpr, vamp = states = tuple(
    cell.stock(cytosol, "ap1a_lysosomal_" + label, U) for label in
    ("carrier", "carrier_gak_hspa8", "uncoated_mpr_rab9", "uncoated_vamp4")
)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("ap1_loaded_platform_access"),
    Ap1Release(loaded=bound, coat=lattice, arf_gdp=inactive, vesicle=vesicle, gak=active,
               hsc=hspa8, engaged=engaged, atp=atp_c, adp=adp_c, pi=phosphate_c,
               ap1=adaptor, arrb=arrestin, receptor=mpr, snare=vamp, cargo=monoester),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
