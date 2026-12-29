"""Optional surface TRPM2 sees free ADP-ribose before ADPRM hydrolysis.

Subunits plus four times assembled channels is conserved. Read ligands
without sequestration. Calcium entry supplies its own co-activator and
the existing clearance pumps. Require a nonzero cytosolic calcium seed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_adprm import adpr
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdprChannel(Component):
    source = (
        "O94759 row 79326 IMP. PMID 18572241 human neutrophil ADPR "
        "EC50 1 micromolar. Assume local 1 micromolar per U and independent "
        "calcium permissiveness at 0.5 U as a synthetic midpoint. Gates "
        "relax in 0.25 T following effective tetramer assembly in 1 T. "
        "Borrow l05_trpv1 ion turnover scales under inward drive. "
        "Ligand clearance is separate, with no channel hydrolysis assigned."
    )
    subunits: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ca_i: Stock = reads_amount(U)
    ca_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    response = parameter(4 / T, nonnegative=True)
    adpr_half = parameter(1 * U, within=(0.001, 1000))
    ca_half = parameter(0.5 * U, within=(0.001, 1000))
    ca_rate = parameter(1 / (U * T), nonnegative=True)
    na_rate = parameter(0.5 / (U * T), nonnegative=True)
    fraction = ligand / (adpr_half + ligand) * ca_i / (ca_half + ca_i)
    assemble = cycle(
        rate=maturation * subunits / 4, per_cycle=[spend(4, subunits), form(1, closed)],
    )
    activate = flow(source=closed, target=opened, rate=response * fraction * closed)
    relax = flow(source=opened, target=closed, rate=response * opened * (adpr_half * (ca_half + ca_i) + ligand * ca_half)
                 / ((adpr_half + ligand) * (ca_half + ca_i)))
    calcium_entry = flow(source=ca_o, target=ca_i, rate=ca_rate * opened * ca_o, publish_total=True)
    sodium_entry = flow(source=na_o, target=na_i, rate=na_rate * opened * na_o, publish_total=True)


subunits = cell.stock(cytosol, "trpm2_subunits", U)
closed = cell.stock(cytosol, "closed_trpm2", U)
opened = cell.stock(cytosol, "open_trpm2", U)
channel = AdprChannel(
    subunits=subunits, closed=closed, opened=opened, ligand=adpr, ca_i=calcium, ca_o=bath,
    na_i=sodium_in, na_o=sodium_out,
)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {subunits: 0 * U, closed: 0 * U, opened: 0 * U}
