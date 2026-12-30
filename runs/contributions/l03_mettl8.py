"""R03 Q9H825 rows 688792-3 and 688795-7. In human HEK293 cells
lacking METTL8, mt-tRNA(Thr) remained nearly fully aminoacylated
(https://doi.org/10.1038/s41467-021-27905-1). Give both forms equal
TARS2 charging rates. Test a modest assumed decoding penalty only.
Resolve Thr, leaving the Ser(UCN) target outside this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.bridge_supply import assemble_supply
from runs.contributions.l03_ears2 import extended
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThrMethylation(Component):
    source = "Q9H825 GO:0052735. Assume free tRNA substrate and 1 T modification time at unit pools."
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=limit * bare, grant=proportional)
    methylate = cycle(rate=activity * enzyme * bare * sam,
                      per_cycle=[spend(1, bare), spend(1, sam), form(1, modified), form(1, sah)],
                      publish_extent=True)


class ThrElongation(Component):
    source = (
        "Q9BW92 PMID 26811336 WT human mtThrRS. Activation: Thr Km "
        "2.5 mM, kcat 5.8/s. Aminoacylation: tRNA Km 1.1 micromolar, "
        "kcat 0.061/s. Use separate illustrative half points of 1 U, "
        "not a common molar calibration. Borrow only the fast activation "
        "ordering. Assume 2/T activation versus 0.5/T transfer to resolve "
        "both stages. ATP half response assumed 1 U. Count active sites "
        "in competent dimers, with bound enzyme protected. Buffer GTP. "
        "Hypothetical demand after the EARS2 step. Use 80 percent relative "
        "decoding without m3C32 as sensitivity assumption, no absolute block."
    )
    ligase: Stock = reads_amount(U)
    thr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    ribosomes: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    half_thr = parameter(1 * U, nonnegative=True)
    half_rna = parameter(1 * U, nonnegative=True)
    activation = parameter(2 / T, nonnegative=True)
    activity = parameter(0.5 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    free_access = share(ligase, capacity=limit * ligase, grant=proportional)
    choice = share(activated, capacity=limit * activated, grant=proportional)
    activate = cycle(
        rate=activation * ligase * thr / (half_thr + thr) * atp / (1 * U + atp),
        per_cycle=[spend(1, ligase), spend(1, thr), spend(1, atp),
                   form(1, activated), form(1, diphosphate)],
        publish_extent=True,
    )
    decode = parameter(1 / (U * U * T), nonnegative=True)
    relative = parameter(0.8, nonnegative=True)
    _charge = activity * activated / (half_rna + bare + modified)
    _extend = decode * ribosomes * peptide
    load_bare = cycle(rate=_charge * bare,
        per_cycle=[spend(1, activated), form(1, ligase), spend(1, bare), form(1, first),
                   form(1, monophosphate)], publish_extent=True)
    load_modified = cycle(rate=_charge * modified,
        per_cycle=[spend(1, activated), form(1, ligase), spend(1, modified), form(1, second),
                   form(1, monophosphate)], publish_extent=True)
    slow = cycle(rate=_extend * first * relative,
        per_cycle=[spend(1, first), spend(1, peptide), form(1, bare), form(1, product)],
        publish_extent=True)
    fast = cycle(rate=_extend * second,
        per_cycle=[spend(1, second), spend(1, peptide), form(1, modified), form(1, product)],
        publish_extent=True)


active = cell.stock(matrix, "active_mettl8", U)
activated = cell.stock(matrix, "tars2_thr_amp", U)
tars = cell.stock(matrix, "active_tars2", U)
sam = cell.stock(matrix, "sam", U)
sah = cell.stock(matrix, "sah", U)
bare = cell.stock(matrix, "trna_thr", U)
modified = cell.stock(matrix, "trna_thr_m3c", U)
first = cell.stock(matrix, "thr_trna_thr", U)
second = cell.stock(matrix, "thr_trna_thr_m3c", U)
thr = cell.stock(matrix, "threonine", U)
product = cell.stock(matrix, "thr_extended_peptide", U)
writer = ThrMethylation(enzyme=active, bare=bare, modified=modified, sam=sam, sah=sah)
extension = ThrElongation(activated=activated, ligase=tars, thr=thr, atp=atp_m, monophosphate=amp, diphosphate=ppi,
                          bare=bare, modified=modified, first=first, second=second,
                          ribosomes=small, peptide=extended, product=product)
parts: tuple[Component, ...] = (writer, extension, *(
    part for enzyme in (active, tars) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced matrix import."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative RARS2 20 T lifetime."),
    )
))
# PPi excess over AMP in this route equals occupied TARS2 sites.
# Vary free RNA at fixed Thr to delay enzyme recycling and extension.
# Unit immature cohort with matched SAM. Supply a Thr pulse for charging.
start: dict[Stock, Quantity] = {
    active: 1 * U, activated: 0 * U, tars: 1 * U, sam: 1 * U, sah: 0 * U, bare: 1 * U, modified: 0 * U,
    first: 0 * U, second: 0 * U, thr: 0 * U, product: 0 * U,
}


# METTL8 (UniProt Q9H825, RHEA:50956) supplies the matrix pool read by ThrMethylation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "METTL8", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# Human TARS2, UniProtKB 2026_04 Q9BW92. Combine matrix entry and maturation into one
# effective transit.
# UniProtKB Q9BW92, RHEA:24624, reviewed subunit annotation, PMID 26811336.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
# The occupied threonyl-AMP state protects its site. Count other available sites in dimers.
# Retain the existing allocation for the mature pool.
tars2_assembly, expression_birth_tars2 = assemble_supply(
    parts, "TARS2", tars, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=True,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="TARS2 precursor loss is illustrative. UniProtKB Q9BW92 supports the assembly.",
)
parts = expression_birth_tars2.parts
start.update(expression_birth_tars2.start)
