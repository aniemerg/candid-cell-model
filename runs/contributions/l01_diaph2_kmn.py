"""R-HSA-5666169. A mitotic DIAPH2-2 pulse assists KMN engagement.

Select a premarked S196 cohort (R-HSA-5666160) instead of assigning
the RhoD-dependent l12_diaph2 pool to a specific splice form. Supply
as prior modified material with one phosphate per unit. PMID 15085137
links CDC42 to attachment via mDia3. PMID 21397845 supports a separate
actin-independent role and dynamic phosphoregulation. Use the Reactome
direction only during early capture, with EB1 and spindle ends permissive.
No inference of stable biorientation or persistent FH2 phosphorylation.

Compare early HEC1 marking and released dynactin with equal KMN inputs
and varying premarked supply. Add bound to both DIAPH2 and GTP-CDC42
totals. Both KMN engagement routes retain KNL1 and return one dynactin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_knl import kmn, attached, dynactin
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticFormin(TransContact):
    source = (
        "Assume one effective GTP-CDC42 contact per accessible pS196 "
        "unit with FMNL2 association 1/(U T) and 2 T residence. "
        "No GTP hydrolysis or dephosphorylation during occupancy."
    )


class AssistedCapture(Component):
    source = (
        "Assume transient contact reused after capture. Additional "
        "engagement hazard equals l01_knl baseline 1/T at 1 U complex."
    )
    regulator: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * regulator * available, publish_extent=True,
                    per_cycle=[move(1, available, engaged), form(1, motor)])


primed = cell.stock(cytosol, "mitotic_diaph2_2_ps196", U)
bound = cell.stock(cytosol, "mitotic_cdc42_gtp_diaph2_2_ps196", U)
parts: tuple[Component, ...] = (
    MitoticFormin(receptor=primed, sites=gtp, occupied=bound),
    AssistedCapture(regulator=bound, available=kmn, engaged=attached, motor=dynactin),
)
start: dict[Stock, Quantity] = {primed: 0 * U, bound: 0 * U}
