"""Q13322 GRB10 on the activated insulin receptor, from the shared adaptor pool.

l05_grb10 owns free GRB10 and its capture by Wnt-engaged LRP6 in
competition with Axin (PMID 17376403). The receptor kinase side named
in the UniProt function was missing.

PMID 12493740 (Wick et al. 2003, J Biol Chem; CHO/IR cells,
differentiated adipocytes and yeast tri-hybrid): GRB10 binds the
kinase regulatory loop of the insulin receptor and inhibits IRS, PI3K
and Akt signaling by physically blocking IRS access to the receptor.
PMID 16434550 (Ramos et al. 2006, Am J Physiol Endocrinol Metab; cell
lines with GRB10 overexpression or knockdown): GRB10 mediates
insulin-stimulated, proteasome-dependent degradation of the receptor.
PMID 15060076 in the entry concerns VEGFR2 and is not used.

Take one free GRB10 onto one phosphorylated surface INSR (l06_insr
active) in a masked state, as l11_grb14 does for the paralog GRB14.
While masked the receptor is not read by GLUT4 release, LAR or the
other consumers of the active pool. It can still enter through coated
pits, which returns the adaptor, and a slow GRB10-dependent loss
retires the masked receptor and returns the adaptor. GRB10 held on
INSR is not available to LRP6, so an insulin pulse lowers GRB10
competition with Axin there. That cross-talk follows from one finite
adaptor pool and has not been shown directly.

Off without free GRB10, which starts at zero. Compare GLUT4 release,
receptor remaining and Axin recruitment across GRB10 supply with and
without insulin. The masked state counts once toward receptor, insulin,
phosphate and GRB10. The ubiquitin ligase and the proteasome are pooled
into the loss rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_grb10 import free
from runs.contributions.l11_grb14 import ReceptorMask, active, internal, pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Grb10ReceptorMask(ReceptorMask):
    source = (
        "PMID 12493740 for regulatory-loop binding and exclusion of IRS. "
        "No rate measured. Borrow the GRB14 mask unchanged: 1/(U T) "
        "capture, 1 T residence, l06_insr uptake retained, one adaptor "
        "per activated receptor unit."
    )


class Grb10ReceptorLoss(Component):
    source = (
        "PMID 16434550, GRB10-dependent receptor degradation after "
        "insulin. Magnitude not transcribed. Assumed 0.1/T from the "
        "masked state, ten times slower than unmasking, lumping "
        "ubiquitination and proteasomal steps. The receptor unit with "
        "its ligand and phosphate is retired into a counted pool and "
        "GRB10 is returned. The masked-state policy is published by the "
        "mask component."
    )
    masked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    loss = parameter(0.1 / T, nonnegative=True)
    retire = cycle(rate=loss * masked,
                   per_cycle=[move(1, masked, retired), form(1, adaptor)], publish_extent=True)


masked = cell.stock(cytosol, "grb10_surface_phospho_insr", U)
retired = cell.stock(cytosol, "grb10_retired_insr_equivalents", U)
parts: tuple[Component, ...] = (
    Grb10ReceptorMask(free=free, signal=active, masked=masked, pits=pit,
                      endosomal=internal).named("l06_grb10_insr_mask"),
    Grb10ReceptorLoss(masked=masked, adaptor=free, retired=retired).named("l06_grb10_insr_loss"),
)
start: dict[Stock, Quantity] = {masked: 0 * U, retired: 0 * U}
