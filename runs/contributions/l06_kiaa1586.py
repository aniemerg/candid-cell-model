"""Q9HCI6 KIAA1586. Divert charged UBC9-SUMO2 into unanchored chains.

PMID 26524493 (Eisenhardt et al. 2015, Nat Struct Mol Biol, purified
human proteins): ZNF451-family enzymes are SUMO2/3 specific and work
through a tandem SIM region. One SIM positions the donor SUMO on the E2
and the other binds a SUMO on the back side of the E2. That region alone
extends a chain, and efficient initiation needs a further region that
recruits the first acceptor. UniProt assigns KIAA1586 ligase activity
from this paper (GO:0061665 IDA).

What is demonstrated is catalysis of SUMO2 chain assembly from the
UBC9 thioester. A cellular substrate of KIAA1586 is not established, so
no protein target is tagged here and polySUMO PML for RNF4 is left
alone. The consequence modeled is on the shared donor: each chain step
discharges one UBC9-SUMO2 of l10_sumo2 that RXRalpha, NR5A1 and the
other SUMO2 clients would otherwise use, and parks SUMO2 in chains until
SENP6 returns it.

Units count SUMO2 monomers held in chains. Chain number and length are
not resolved. SUMO2 is counted once in mature, E1-loaded, E2-charged,
client-bound or chain form. Nothing happens without a SUMO2 pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_sumo2 import charged, free, mature, senp6
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ChainAssembly(Component):
    source = (
        "PMID 26524493, in vitro chain formation. No turnover number is "
        "converted. Assumed: extension at 1/(U T) per enzyme and donor, "
        "saturating in existing chain units with a 0.5 U half effect, and "
        "initiation on free mature SUMO2 at one quarter of that scale "
        "because KIAA1586 shares the tandem SIM region while its acceptor "
        "recruitment is not characterized. The enzyme is read and "
        "retained. SENP6 chain editing is assumed at 1/(U T), twice the "
        "0.5/(U T) single-tag editing of l10_rxra, on the premise that "
        "SENP6 prefers chains. The factor is a placeholder. Each step "
        "releases one mature SUMO2. SENP6 is read, not consumed."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    initiation = parameter(0.25 / (U * U * T), nonnegative=True)
    elongation = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    editing = parameter(1 / (U * T), nonnegative=True)
    begin = cycle(
        rate=initiation * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(2, units), form(1, discharged)],
        publish_extent=True,
    )
    extend = cycle(
        rate=elongation * enzyme * donor * units / (half + units),
        per_cycle=[spend(1, donor), form(1, units), form(1, discharged)],
        publish_extent=True,
    )
    trim = flow(source=units, target=acceptor, rate=editing * protease * units,
                publish_total=True)


active = cell.stock(nucleus, "active_kiaa1586", U)
units = cell.stock(nucleus, "unanchored_sumo2_chain_units", U)
parts: tuple[Component, ...] = (
    ChainAssembly(enzyme=active, donor=charged, acceptor=mature, units=units,
                  discharged=free, protease=senp6).named("l06_kiaa1586_chain_assembly"),
    # Abundance is unknown. Assumed a tenth of the unit enzymes of this pathway.
    synthesis(active, 0.01 * U / T, source="Assumed supply holding 0.1 U nuclear KIAA1586."),
    degradation(active, 0.1 / T, source="Borrow the 10 T nuclear lifetime used for SENP6."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, units: 0 * U}
