"""Q8N1B4. PMID 25799061, mammalian EARP and transferrin recycling.
Use one VPS51, VPS52 and VPS53 with either VPS50 (syndetin) or
VPS54. Supplement the preassembled soluble GARP cohort. Each
committed EARP carrier retains one apo-transferrin and TFRC until
surface return, competing with Rab12 diversion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arl5b import soluble
from runs.contributions.l11_tbc1d17 import waiting, tfrc, apo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetherAssembly(Component):
    source = (
        "Assume stable complexes on this timescale and cooperative "
        "assembly of the shared trimer. Borrow unit-input capture "
        "from ARL5B, followed by 2 T return as for Rab15 with "
        "permissive fusion machinery. No catalytic role for VPS52."
    )
    vps51: Stock = reads_amount(U)
    vps52: Stock = reads_amount(U)
    vps53: Stock = reads_amount(U)
    vps50: Stock = reads_amount(U)
    vps54: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    earp: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * vps51 * vps52 * vps53,
                     per_cycle=[move(1, vps52, trimer), spend(1, vps51), spend(1, vps53)])
    golgi = cycle(rate=binding * trimer * vps54, per_cycle=[move(1, trimer, garp), spend(1, vps54)])
    endosome = cycle(rate=binding * trimer * vps50, per_cycle=[move(1, trimer, earp), spend(1, vps50)])
    capture = cycle(rate=binding * earp * cargo, per_cycle=[move(1, earp, held), spend(1, cargo)])
    recycle = cycle(rate=return_rate * held,
                    per_cycle=[move(1, held, earp), form(1, receptor), form(1, ligand)], publish_extent=True)


vps50, vps51, vps52, vps53, vps54 = subunits = tuple(
    cell.stock(cytosol, f"free_vps{n}", U) for n in range(50, 55)
)
trimer = cell.stock(cytosol, "vps51_52_53", U)
earp = cell.stock(cytosol, "assembled_earp", U)
held = cell.stock(cytosol, "earp_tfrc_apo", U)
parts: tuple[Component, ...] = (
    TetherAssembly(vps51=vps51, vps52=vps52, vps53=vps53, vps50=vps50, vps54=vps54,
                   trimer=trimer, garp=soluble, earp=earp, cargo=waiting, held=held,
                   receptor=tfrc, ligand=apo),
    Access(pool=trimer).named("garp_earp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*subunits, trimer, earp, held)}
