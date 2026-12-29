"""R-HSA-8873850. STARD5 buffers free bile acids in the cytosol.

In the optional hepatic bile acid pulses compare FXR loading in
l10_fxr_p160 and the sulfation, glucuronidation and CoA ligation of
free bile acids with and without STARD5. A bound bile acid is withheld
from all of them and returns when the free pool falls, so STARD5
flattens and prolongs a pulse. The four bile acids compete for one
cavity, and free STARD5 is the partner that runs short when total bile
acid approaches its amount. Each bound state holds one STARD5 and one
bile acid. Nothing is consumed. Without bile acid STARD5 stays free.
No transfer between membranes is represented.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ca24g import cholate
from runs.contributions.l05_dca24 import dca
from runs.contributions.l06_cdca import cdca
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gba2 import acid as lca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BileAcidCavity(Component):
    source = (
        "Reactome R-HSA-8873850 with Q9NSY2. Létourneau et al. 2012 J "
        "Lipid Res 53:2677 (PMID 23018617), purified human STARD5 by "
        "NMR and calorimetry: association constants 6.3e4 per M for "
        "chenodeoxycholate and 1.8e4 per M for cholate, in the "
        "internal cavity, with no cholesterol binding (PMID 23337244). "
        "Measured: those two constants, 16 and 56 micromolar as "
        "dissociation constants, or 16 U and 56 U at the 1 micromolar "
        "per U of l05_cdca24. "
        "Assumed: Reactome lists deoxycholate and lithocholate, for "
        "which these papers give no constant. They take the "
        "chenodeoxycholate value. Release at 1/T as l10_fxr_p160 "
        "assumes for the receptor, one bile acid per STARD5, and no "
        "loss of the occupied protein."
    )
    carrier: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    half = parameter(16 * U, within=(0.001, 1000))
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=release * carrier * ligand / half,
                 per_cycle=[spend(1, carrier), spend(1, ligand), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, carrier), form(1, ligand)])


free = cell.stock(cytosol, "free_stard5", U)
_ligands = (
    ("cdca", cdca, 16 * U),
    ("cholate", cholate, 56 * U),
    ("dca", dca, 16 * U),
    ("lca", lca, 16 * U),
)
bound = {label: cell.stock(cytosol, f"stard5_{label}", U) for label, _, _ in _ligands}
parts: tuple[Component, ...] = (
    *(BileAcidCavity(carrier=free, ligand=ligand, occupied=bound[label],
                     half=half).named(f"l10_stard5_{label}_binding")
      for label, ligand, half in _ligands),
    Access(pool=free).named("l10_free_stard5_access"),
    synthesis(free, 0.05 * U / T, source="Assume balanced supply at 1 U. No Translation makes STARD5."),
    degradation(free, 0.05 / T, source="Assumed 20 T lifetime of the free protein."),
)
# 74800 copies per hepatocyte (PMID 35579278) support presence in liver but
# do not set U. Other cell types are not inferred.
start: dict[Stock, Quantity] = {free: 1 * U, **{stock: 0 * U for stock in bound.values()}}
