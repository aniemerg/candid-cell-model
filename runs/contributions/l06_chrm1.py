"""UPB-P11229-Q9BVK8. PMID 21056967, heterologous muscarinic
receptor trafficking. Restrict the M1 extrapolation to a conditional
pulse, without transferring the magnitude of M3 effects. Assume free
TMEM147 outside the NOMO assemblies can transiently retain an ER M1.
Compare NOMO assembly and surface IP3 at matched receptor synthesis
pulses. ER, retained, surface and occupied sum to the supplied cohort.
Each retained receptor holds one TMEM147, each occupied one agonist.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_nomo3 import tmem
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2, plc
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_chrne import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscarinicDelivery(Component):
    source = (
        "P11229. Use 1 T unit encounters, residence and export, "
        "with subsequent GPCR loss outside this pulse. Borrow the "
        "B2 Gq/PLC coupling approximation at low coactivation, "
        "buffering G proteins, nucleotides and water."
    )
    er: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    retain = cycle(rate=capture * er * partner, per_cycle=[move(1, er, retained), spend(1, partner)])
    escape = cycle(rate=off * retained, per_cycle=[move(1, retained, er), form(1, partner)])
    deliver = flow(source=er, target=surface, rate=export * er, publish_total=True)
    engage = cycle(rate=binding * surface * agonist,
                   per_cycle=[move(1, surface, occupied), spend(1, agonist)])
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, surface), form(1, agonist)])
    cleave = cycle(rate=activity * enzyme * lipid * occupied / (1 * U + occupied),
                   per_cycle=[move(1, lipid, dag), form(1, ip3)], publish_extent=True)


er, retained, surface, occupied = (
    cell.stock(cytosol, name, U) for name in ("er_chrm1", "er_chrm1_tmem147", "surface_chrm1", "ach_chrm1")
)
parts: tuple[Component, ...] = (
    # BACE1 capture in l09_bace1_chrm1 draws on the same surface receptor
    # as agonist engagement.
    Access(pool=surface).named("l06_surface_chrm1_access"),
    MuscarinicDelivery(er=er, partner=tmem, retained=retained, surface=surface, agonist=ligand,
                       occupied=occupied, enzyme=plc, lipid=pip2, dag=dag, ip3=ip3),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, retained, surface, occupied)}
