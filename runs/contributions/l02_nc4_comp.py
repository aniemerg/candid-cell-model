"""P20849 PMID 15047691 reports recombinant NC4 recognition of
the C-terminal region of COMP. Follow the released alpha1(IX)
domain after MMP13 clipping, assuming that this form still folds
and presents the contact. Do not transfer measured heparin affinity
to a particular surface proteoglycan. Select a low-occupancy patch
where immobilizing a COMP pentamer leaves it unavailable to mobile
MATN3 and type II collagen. No direct masking of all arms inferred.

At matched intact IX and COMP vary MMP13. Compare MATN3 bridge
formation and COMP-assisted type II pairing. Count five COMP chains
and one NC4 per held state, without the residual IX backbone.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_col9_nc4 import domain
from runs.contributions.l02_comp import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NcFourContact(SkaPairing):
    source = "Assume 1/(U T) capture and 1 T release like the MATN3:COMP comparator."


held = cell.stock(cytosol, "matrix_released_nc4_comp", U)
parts: tuple[Component, ...] = (NcFourContact(first=domain, second=active, pair=held, off=1/T),)
start: dict[Stock, Quantity] = {held: 0 * U}
