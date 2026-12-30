"""Q92600. Chen et al., Mol Cell 2014, S1097276514002676,
human CNOT9:CNOT1 structures and TNRC6 recruitment. Model the
cytoplasmic cofactor role. Assume the existing guide-bound VAPA
cohort presents TNRC6 and allow a CNOT9-containing CAF1 module
to engage it without additional CCR4b. No direct CNOT9 specificity
for VAPA inferred. Alternate docking arrangements unresolved.

Compare equal CNOT1 and guide inputs with and without CNOT9 for
free CNOT1:CAF1 available to CCR4b and VAPA short tails. Count
one scaffold, CAF1 and CNOT9 per ternary or engaged assembly and
one VAPA and guide in engaged. Recycle the intact nuclease module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l04_cnot6l as ccr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tnrc6Capture(Component):
    source = "Split 1 T unit-input shortening into two assumed 0.5 T steps. Retain 80 to 12 A tail change."
    enzyme: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    encounter = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    dock = cycle(rate=encounter * enzyme * target,
                 per_cycle=[move(1, enzyme, engaged), spend(1, target)])
    trim = cycle(rate=turnover * engaged,
                 per_cycle=[move(1, engaged, enzyme), form(1, guide), form(1, short), form(68, amp)],
                 publish_extent=True)


free = cell.stock(cytosol, "free_cnot9", U)
assembly = cell.stock(cytosol, "cnot1_cnot7_cnot9", U)
engaged = cell.stock(cytosol, "cnot1_cnot7_cnot9_vapa_mir106", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional CNOT9 pulse."),
    degradation(free, 0.1 / T, source="Borrow CCR4b free lifetime of 10 T."),
    Access(pool=free).named("cnot9_access"),
    Access(pool=assembly).named("cnot9_module_access"),
    # Assume 2/(U T) binding and 0.5/T dissociation as for CCR4b capture.
    CapPartner(cap=ccr.module.assembled, partner=free, occupied=assembly).named("cnot9_docking"),
    Tnrc6Capture(enzyme=assembly, target=ccr.vapa.bound, engaged=engaged,
                 guide=ccr.vapa.ready, short=ccr.inactive, amp=ccr.module.caf.amp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, assembly, engaged)}


# Human CNOT9 (UniProtKB Q92600, GO:0005829 cytosol, TAS) supplies CapPartner.
# Human CNOT9 can associate with CNOT1 in the cytoplasmic CCR4-NOT complex. Consider only a
# free chain available to CNOT1. Self-association is also reported. Do not equate a chain with
# a complete nuclease complex. UniProtKB Q92600, Chen et al. Molecular Cell 2014 PII
# S1097276514002676.
# Supply a free CNOT9 chain for CNOT1 recruitment. Count only the available monomer fraction
# and keep self-association outside this cohort. Assume one cytosolic maturation delay before
# use.
# Human Protein Atlas hepatocytes, ENSG00000144580, 28.6 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 299/400 T from the UniProt chain length. Select CNOT9 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "CNOT9", free, location="cytosol", route="fold",
    resident=True, residues=299, ncpm=28.6, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
