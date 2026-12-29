"""Compare VAMP4 return and OSBP exchange at matched calcium
with varying BAIAP3. Count one protein and PI4P in both recruited
and primed. Primed retains one GARP-held carrier. Fusion returns
PI4P and GARP, passing the cis quartet to the existing NSF reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps53 import held, membrane
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_stx6 import target, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetrogradePriming(Component):
    source = (
        "O94812 PMID 28626000 neuroendocrine retrograde transport, "
        "PI4P binding and calcium-enhanced VAMP4 interaction. Assume "
        "one PI4P per Golgi-associated BAIAP3 and permissive endosome "
        "lipid. Model optional assisted pairing of GARP-held carriers "
        "with STX6 sets. Assume rapid calcium equilibrium with 1 U "
        "midpoint and twofold enhancement over basal encounter. "
        "Borrow STX6 binding and release, test twice the unassisted "
        "pairing rate without inferring measured fusion acceleration."
    )
    protein: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * protein * lipid,
                 per_cycle=[move(1, protein, recruited), spend(1, lipid)])
    detach = cycle(rate=release * recruited,
                   per_cycle=[move(1, recruited, protein), form(1, lipid)])
    engage = cycle(rate=binding * recruited * carrier * (1 + ca / (1 * U + ca)),
                   per_cycle=[move(1, recruited, primed), spend(1, carrier)])
    escape = cycle(rate=release * primed,
                   per_cycle=[move(1, primed, recruited), form(1, carrier)])
    fuse = cycle(rate=pairing * primed * target,
                 per_cycle=[move(1, target, cis), move(1, primed, protein), form(1, lipid), form(1, garp)],
                 publish_extent=True)


protein = cell.stock(cytosol, "mobile_baiap3", U)
recruited = cell.stock(cytosol, "golgi_pi4p_baiap3", U)
primed = cell.stock(cytosol, "pi4p_baiap3_garp_vamp4", U)
parts: tuple[Component, ...] = (
    RetrogradePriming(protein=protein, lipid=pip, recruited=recruited, ca=calcium,
                      carrier=held, primed=primed, target=target, garp=membrane, cis=cis),
    Access(pool=protein).named("baiap3_access"),
    Access(pool=recruited).named("baiap3_docked_access"),
    Access(pool=primed).named("baiap3_primed_access"),
    synthesis(protein, 0 * U / T, source="Optional neuroendocrine BAIAP3 pulse."),
    degradation(protein, 0.1 / T, source="Borrow RHOBTB3 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (protein, recruited, primed)}
