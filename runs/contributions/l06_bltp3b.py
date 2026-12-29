"""A tracer comparison for the proposed role of GARP in lipid transfer.

Supply one U endosomal phosphatidylethanolamine tracer, varying ARL5B
recruitment with equal soluble GARP. Measure redistribution into Golgi
membrane and retention of GARP at contacts. The membrane pairing and
direction of net transport in cells remain uncertain. Neither cargo
fusion nor bulk endosome movement is inferred from lipid exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_arl5b as traffic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BridgeRecruitment(Component):
    source = (
        "A0JNW5 rows 2460–3 (IDA), PMID 35499567 Fig 1D, fluorescent "
        "PE transfer between liposomes and localization to early endocytic "
        "carriers. Hypothesize that TGN-associated GARP can hold one "
        "BLTP3B bridge at an endosome contact. Use equal exchange rates "
        "for equally sized membranes, no intrinsic direction. Assume "
        "a 2 T residence matching ARL5B-GARP redistribution, 1/T capture "
        "and transfer at unit partners, proportional access above 2/T."
    )
    garp: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(garp, capacity=ceiling * garp, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * garp * soluble,
                    per_cycle=[spend(1, garp), spend(1, soluble), form(1, contact)])
    detach = cycle(rate=release * contact,
                   per_cycle=[spend(1, contact), form(1, garp), form(1, soluble)])
    forward = flow(source=endosome, target=golgi, rate=exchange * contact * endosome, publish_total=True)
    reverse = flow(source=golgi, target=endosome, rate=exchange * contact * golgi, publish_total=True)


soluble = cell.stock(cytosol, "soluble_bltp3b", U)
contact = cell.stock(cytosol, "garp_bltp3b_contact", U)
endosome = cell.stock(cytosol, "endosomal_pe_tracer", U)
golgi = cell.stock(cytosol, "golgi_pe_tracer", U)
bridge = BridgeRecruitment(
    garp=traffic.membrane, soluble=soluble, contact=contact, endosome=endosome, golgi=golgi,
)
parts: tuple[Component, ...] = (bridge,)
# Closed protein pulse. Supply BLTP3B explicitly with the tracer.
start: dict[Stock, Quantity] = {soluble: 0 * U, contact: 0 * U, endosome: 0 * U, golgi: 0 * U}
