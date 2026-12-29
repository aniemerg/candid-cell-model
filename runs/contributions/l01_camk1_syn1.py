"""Optional CaMKI-CaM pulse on mobile SYN1 at Ser9.

Q14012/P17600. PMC6674776 identifies site 1 as shared with PKA
and supports PKA dominance in mature synapses. Use CaMKI only in
the preactivated biochemical comparison. doi:10.1038/326704a0 and
PMC2115537 motivate weaker filament bundling after site 1 marking.
Transfer this property of the same mark to CaMKI-treated SYN1.

At equal ERK2 compare mobile SYN1 available for MAPK phosphorylation
and filament remaining for Arp2/3. Add both marked forms to SYN1,
one phosphate per mark and two ACTB units per bundle. Ignore mixed
marks during the short pulse. No assumption about vesicle release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_syn1 import syn
from runs.contributions.l06_camk1 import active
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SiteOne(Component):
    source = (
        "Borrow EIF4G3 transfer hazard assuming dilute clients. "
        "Assume half of unmarked bundling activity and unchanged "
        "2 T residence. TrkBundling owns unmarked SYN1 access."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=transfer * enzyme * free * atp,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    pair = cycle(rate=capture * marked * actin * actin,
                 per_cycle=[move(1, marked, bundle), spend(2, actin)], publish_extent=True)
    release = cycle(rate=off * bundle, per_cycle=[move(1, bundle, marked), form(2, actin)])


marked = cell.stock(cytosol, "syn1_pser9", U)
bundle = cell.stock(cytosol, "syn1_pser9_actb_bundle", U)
parts: tuple[Component, ...] = (
    SiteOne(enzyme=active, free=syn, marked=marked, bundle=bundle, actin=filament,
            atp=atp_c, adp=adp_c).named("camk1_syn1_siteone"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, bundle: 0 * U}
