"""R-HSA-2731075. Distinguish intact interstitial collagen from gelatin.

PMID 3159726 reports mouse mammary epithelial surface heparan sulfate
proteoglycan binding to I, III and V but not denatured I at physiological
ionic strength. Apply this specificity to a mature human syndecan-1
cohort. Count one effective HS-dependent contact per receptor and
trimer, without inferring a chain count. Do not consume a free
Golgi heparan site when loading an already processed surface pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanAccess(Component):
    source = "Allow three simultaneous unit trimer demands before proportional sharing."
    available: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class InterstitialHSContact(MatrixContact):
    source = (
        "Borrow 1 T unit encounter and 2 T residence from competing "
        "integrin contacts for an equal-rate comparison. Select one "
        "exposed matrix patch per trimer. No direct talin dependence. "
        "Assume release before matrix processing."
    )


surface = cell.stock(cytosol, "surface_hs_sdc1", U)
parts: tuple[Component, ...] = (SyndecanAccess(available=surface),)
start: dict[Stock, Quantity] = {surface: 0 * U}
contacts: dict[str, Stock] = {}
for label, matrix in (("i", collagen), ("iii", third), ("v", cut)):
    contact = cell.stock(cytosol, "sdc1_collagen_" + label, U)
    contacts[label] = contact
    start[contact] = 0 * U
    parts += (InterstitialHSContact(receptor=surface, matrix=matrix,
                                    bound=contact).named("sdc1_" + label),)
# At matched matrix input vary surface SDC1. Compare DDR1 priming
# and mobile fibronectin retention on intact versus denatured I.
# Include all contacts in receptor totals and one corresponding
# trimer per contact. Tissue-specific abundances remain unspecified.
