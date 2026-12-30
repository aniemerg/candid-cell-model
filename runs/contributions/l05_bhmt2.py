"""BHMT2 supplies two methionines per donor plus homocysteine pair.

R03 Q9H2M3 GO:0061627. Purified human BHMT2 (PMC2276374) supports
Zn-dependent use of S-methylmethionine. UniProt Q9H2M3 reaction gives
two products, one from each carbon skeleton. Pool with the methionine
released by Elongator. P56192 MARS1 EC 6.1.1.10 supplies charging
stoichiometry. Protons and amino acid activation intermediates implicit.

Track explicitly charged t6A initiators through a subset of starts on
licensed MAP1B. Other starts use the background supply. On commitment
return the carrier immediately and count one Met incorporated by extent.
The eIF2 step is implicit in competent ribosomes. These are synthetic
low-occupancy rates, chosen for a 1 T timescale at unit stocks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions import l05_cap as cap, translation as tr
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_keops import modified
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l06_cbs import homocysteine as hcy


class MethionineSalvage(Component):
    source = "PMC2276374 and Q9H2M3. No flux without the optional donor."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    salvage = cycle(
        rate=transfer * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(2, met)],
        publish_extent=True,
    )


class InitiatorCharging(Component):
    source = "P56192 and CPX-2716. Assume rapid recycling after start recognition."
    enzyme: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    charge = cycle(
        rate=ligation * enzyme * carrier * met * atp,
        per_cycle=[spend(1, carrier), spend(1, met), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    initiate = cycle(
        rate=loading * licensed * free * charged,
        per_cycle=[spend(1, free), spend(1, charged), form(1, engaged), form(1, carrier)],
        publish_extent=True,
    )


bhmt2 = cell.stock(cytosol, "active_bhmt2", U)
mars1 = cell.stock(cytosol, "active_mars1", U)
smm = cell.stock(cytosol, "s_methylmethionine", U)
charged = cell.stock(cytosol, "charged_initiator_t6a", U)
salvage = MethionineSalvage(enzyme=bhmt2, donor=smm, acceptor=hcy, met=met)
charging = InitiatorCharging(
    enzyme=mars1, met=met, carrier=modified, charged=charged, atp=atp_c, amp=amp, ppi=ppi,
    licensed=cap.licensed, free=tr.free, engaged=cap.engaged,
)
parts: tuple[Component, ...] = (salvage, charging, *(
    process for enzyme in (bhmt2, mars1) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume 1 U steady active supply."),
        degradation(enzyme, 0.1 / T, source="Assume a 10 T lifetime."),
    )
))
start: dict[Stock, Quantity] = {bhmt2: 1 * U, mars1: 1 * U, smm: 0 * U, charged: 0 * U}


# MARS1 (UniProt P56192, RHEA:13481) supplies the cytosol pool read by InitiatorCharging.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MARS1", mars1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
