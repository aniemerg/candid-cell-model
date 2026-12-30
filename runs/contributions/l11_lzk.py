"""An optional neuronal kinase pulse upstream of l01_marcksl1.

Supply inactive MKK4 and preprimed JNK, with a MARCKSL1 pulse. Follow
modification.activate.extent with and without LZK catalysis. This path
can both supply active JNK and draw ATP away from linker modification.
The basal JNK source and active JNK loss stay with l01_marcksl1.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_marcksl1 import jnk
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalKinases(Component):
    source = (
        "R03 O43283 row 41622 (IDA) and 41631 (ISS, P45985 in neurons). "
        "PMID 27511108, mammalian neuronal LZK-MKK4-JNK signaling. "
        "Assume two ATP equivalents for complete MKK4 activation, and "
        "one for MKK4 to finish already threonine-primed JNK. Lump binding "
        "and phosphorylation, without explicit scaffolds or reverse steps. "
        "Assume one ATP turnover per kinase U and T at unit substrates, "
        "as in l01_marcksl1. Phosphate retained on activated proteins."
    )
    lzk: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    initiation = parameter(0.5 / (U * U * T), nonnegative=True)
    propagation = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=initiation * lzk * resting * atp,
        per_cycle=[move(1, resting, active), move(2, atp, adp)], publish_extent=True,
    )
    relay = cycle(
        rate=propagation * active * primed * atp,
        per_cycle=[move(1, primed, product), move(1, atp, adp)], publish_extent=True,
    )


lzk = cell.stock(cytosol, "active_map3k13", U)
resting = cell.stock(cytosol, "resting_mkk4", U)
active = cell.stock(cytosol, "active_mkk4", U)
primed = cell.stock(cytosol, "thr_primed_jnk", U)
cascade = NeuronalKinases(
    lzk=lzk, resting=resting, active=active, primed=primed, product=jnk, atp=atp_c, adp=adp_c,
)
# MAP3K13 forms a 2-chain enzyme. Mature MAP3K13 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
map3k13_assembly = homomer(
    "MAP3K13", cytosol, lzk, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB O43283 (MAP3K13), RHEA:17989. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(map3k13_assembly.chain, 0.1 * U / T, source="Assume delivery balances active LZK retirement.")
loss = degradation(lzk, 0.1 / T, source="Borrow shared JNK 10 T mean lifetime.")
retire = degradation(active, 0.1 / T, source="Assume MKK4 is stable before activation then like JNK.")
parts: tuple[Component, ...] = (cascade, supply, loss, retire)
start: dict[Stock, Quantity] = {lzk: 1 * U, resting: 0 * U, active: 0 * U, primed: 0 * U}
parts = (*parts, *map3k13_assembly.parts)
start.update(map3k13_assembly.start)
