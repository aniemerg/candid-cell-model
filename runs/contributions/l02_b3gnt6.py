"""Compete with C1GALT1 in a colonic mucin context and supply GCNT3.

Q6ZMB0 RHEA:46880. PMID 7655172 measured colonic tissue activity.
The reported 3.3 mM Km and 4.5 nmol/h/mg maximum concern synthetic
GalNAc-alpha-benzyl. Use a replaceable acceptor half-point on protein
and no conversion of tissue mass to active enzyme. O95395 supports
GCNT3 beta1,6 branching of core 3. R-HSA-914012 and PMC4002258
support human C2GnT2 action on core 1 as well. Assume equal effective
1 U acceptor half-points because peptide context varies. Share turnover
across core 2 and core 4 formation at 0.5 U/T per isolated unit input.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_galnt1 import initiated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core1, core2
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class MucinBranch(Component):
    source = (
        "Assume common accessible GalNAc sites. Use synthetic 1 U "
        "half-response and match C1GALT1 unit input rate. Allow both "
        "reference demands before sharing. Use GCNT1 comparison rate "
        "0.5/T at unit enzyme and donor. Protons buffered."
    )
    synthase: Stock = reads_amount(U)
    brancher: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    core1: Stock = reads_amount(U)
    core2: Stock = reads_amount(U)
    core3: Stock = reads_amount(U)
    core4: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    branch_half = parameter(1 * U, within=(0.001, 1000))
    branching = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=ceiling * site, grant=proportional)
    extend = cycle(rate=activity * synthase * donor * site / (half + site),
                   per_cycle=[move(1, site, core3), move(1, donor, udp)], publish_extent=True)
    _available = branching * brancher * donor / (branch_half + core1 + core3)
    branch_one = cycle(rate=_available * core1,
                       per_cycle=[move(1, core1, core2), move(1, donor, udp)], publish_extent=True)
    branch = cycle(rate=_available * core3,
                   per_cycle=[move(1, core3, core4), move(1, donor, udp)], publish_extent=True)


b3gnt6 = golgi_stock("active_b3gnt6")
gcnt3 = golgi_stock("active_gcnt3")
core3 = golgi_stock("o_glycan_core3")
core4 = golgi_stock("o_glycan_core4")
route = MucinBranch(synthase=b3gnt6, brancher=gcnt3, site=initiated, core1=core1,
                    core2=core2, core3=core3, core4=core4,
                    donor=lumen, udp=udp)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (b3gnt6, gcnt3) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional colonic Golgi delivery."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T lifetime like C1GALT1."),
    )),
)
# With both enzymes supplied compare core 1 extension at equal GalNAc
# inputs and variable luminal UDP-GlcNAc. New branches retain one site
# each. Add branch_one extent to core3 + 2*core4 for UDP released here.
start: dict[Stock, Quantity] = {s: 0 * U for s in (b3gnt6, gcnt3, core3, core4)}
