"""Q9P109 GCNT4 (C2GnT3). A core 2 brancher that leaves core 3 alone.

Measured, qualitative (PMID 10753916): a secreted insect-cell form
showed exclusive core 2 beta1,6-GlcNAc transfer, with the product on
core 1-pNP confirmed by NMR. Coexpression with CD43 in CHO cells
confirmed core 2 and revealed no I branching. Transcript is
selectively high in thymus and low elsewhere. No trafficking role
is reported, so none is modeled. The enzyme is a Golgi resident.

Draw on the shared core 1 sites and luminal UDP-GlcNAc that GCNT1
and GCNT3 use. Unlike GCNT3 in l02_b3gnt6, core 3 is not an
acceptor, so supplying GCNT4 raises core 2 without making core 4.
Compare equal GCNT3 and GCNT4 inputs at fixed GalNAc sites: both
lower ST3GAL1 capping and core 1 sulfation, only one consumes
core 3. Arrival is conditional at zero outside a thymic setting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core1, core2
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class ExclusiveCoreTwo(Component):
    source = (
        "Assumed rate. Match the GCNT1 comparison in l10_st3gal1, "
        "0.5/T at unit enzyme, donor and site, dilute in both "
        "substrates. Constants in PMID 10753916 concern synthetic "
        "core 1-pNP and a truncated enzyme and are not mapped to U. "
        "One UDP-GlcNAc spent and one UDP released per branch. The "
        "enzyme is read and retained. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    core1: Stock = reads_amount(U)
    core2: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    branching = parameter(0.5 / (U * U * T), nonnegative=True)
    branch = cycle(rate=branching * enzyme * core1 * donor,
                   per_cycle=[move(1, core1, core2), move(1, donor, udp)], publish_extent=True)


active = golgi_stock("active_gcnt4")
parts: tuple[Component, ...] = (
    ExclusiveCoreTwo(enzyme=active, core1=core1, core2=core2, donor=lumen, udp=udp).named("l02_gcnt4_core2"),
    synthesis(active, 0 * U / T, source="Conditional thymus-associated Golgi GCNT4 delivery."),
    degradation(active, 0.05 / T, source="Borrow the 20 T lifetime used for GCNT1 and GCNT3."),
)
# Core 2 made here adds to GCNT1 and GCNT3 output in the shared pool.
# Add this extent to their UDP release when balancing UDP-GlcNAc.
start: dict[Stock, Quantity] = {active: 0 * U}
