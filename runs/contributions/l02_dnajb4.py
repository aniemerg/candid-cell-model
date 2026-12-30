"""Q9UDY4. PMID 43008019 identifies DNAJB4 among the J proteins
supporting HSF1 monomerization. Test only a nuclear-accessible pulse
with imported HSPA8. Do not infer HSPA6 specificity or transfer
hepatocyte total abundance into nuclear dimer counts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dnajb1 import trimer, retained, factor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class AlternativeHsfReset(Component):
    source = (
        "Match DNAJB1 one T encounters at unit inputs, one T residence "
        "and one effective ATP turnover. Assume one DNAJB4 dimer and "
        "one HSPA8 per engagement. Allow two unit demands per T."
    )
    helper: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    helper_access = share(helper, capacity=limit * helper, grant=proportional)
    enzyme_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    client_access = share(client, capacity=limit * client, grant=proportional)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = cycle(rate=capture * client * helper * enzyme * atp,
                     per_cycle=[move(1, client, engaged), spend(1, helper),
                                spend(1, enzyme), move(1, atp, adp)])
    reset = cycle(rate=turnover * engaged,
                  per_cycle=[spend(1, engaged), form(3, monomer), form(1, helper),
                             form(1, enzyme), form(1, pi)], publish_extent=True)


free = cell.stock(nucleus, "available_dnajb4_dimer", U)
held = cell.stock(nucleus, "hsf1_trimer_dnajb4_hspa8_atp", U)
parts: tuple[Component, ...] = (
    AlternativeHsfReset(helper=free, enzyme=retained, client=trimer, engaged=held,
                        monomer=factor, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional nuclear input only."),
    degradation(free, 0.05 / T, source="Borrow DNAJB1 free lifetime."),
)
# With fixed Hikeshi vary free helper. Compare DNAJB1 engagement.
# Both engaged pools retain three HSF1 and one ATP per HSPA8.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_dnajb4 = measured_lifetime("DNAJB4", free)
parts = life_dnajb4.renew(parts)
start.update(life_dnajb4.start)
