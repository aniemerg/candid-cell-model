"""Q9NXV2. PDB 8U80 and PMID 37450587, structural work on
KCTD5-CUL3-G beta gamma. Resolve 5:5:5 capacity as independent
sites, excluding alpha-bound dimers. Select GNB1-GNG2 as supplied
by l12_gng2. Compare GIRK and Go assembly at equal dimer supply.
Count one beta and one gamma per held, tagged or retired equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_spop import core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PentamerLoading(Component):
    source = (
        "Five paired CUL3-RBX1 inventory units allocate ten arms to "
        "two pentamers. Assume rapid mixing and irreversible assembly "
        "during the pulse. At 1 U of each input activate 1 U of sites "
        "per T as in SPOP. Counts express ratios, not a seven-body collision."
    )
    pentamer: Stock = reads_amount(U)
    cores: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    loading = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=loading * pentamer * cores,
                     per_cycle=[spend(2, pentamer), spend(5, cores), form(10, sites)])


class DimerTag(Recognition):
    source = (
        "Borrow FEM1A 1/(U T) binding and commitment, 0.5/T escape. "
        "One package commits one dimer. Pool membrane extraction "
        "and loss of both subunits into a single proteasome job."
    )


pentamer, sites, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "kctd5_pentamer", "crl3_kctd5_sites", "kctd5_gnb1_gng2",
        "tagged_gnb1_gng2", "proteasome_gnb1_gng2", "retired_gnb1_gng2",
    )
)
parts: tuple[Component, ...] = (
    PentamerLoading(pentamer=pentamer, cores=core_c, sites=sites),
    DimerTag(free=sites, client=partner, complexed=held, donor=donor, tagged=tagged),
    Access(pool=sites).named("kctd5_sites_access"),
    Access(pool=held).named("kctd5_client_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_gnb1_gng2"),
    Process(bound=busy, free=free, products=products).named("process_gnb1_gng2"),
    synthesis(pentamer, 0 * U / T, source="Optional preassembled KCTD5 pentamer pulse."),
    degradation(sites, 0.1 / T, source="Borrow SPOP idle lifetime per arm, ignoring correlated loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
