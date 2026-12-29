"""P43220 GO:0044508 and GO:0007189. Cryo-EM of human GLP-1,
rabbit receptor and Gs (doi:10.1038/nature22394) supports a single
ligand per activated receptor. Use this topology in an optional human
surface cohort with one ligand unit per occupied receptor. Hold the
peptide and receptor pools closed during a short pulse. No downstream
secretory response inferred.

Assume 1 T binding and residence at unit input. Borrow ADRB2 exchange
at unit GTP and trimer amounts. Both adrenergic routes and GLP1R
draw on one available Gs inventory. Only the existing GTPase resets
G alpha and only the existing cyclase makes cAMP from this signal."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions import l12_adrb2 as gs
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l10_cyclase import gtp, gdp


class GlpReceptor(Component):
    source = __doc__
    peptide: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    coupling = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=binding * peptide * receptor,
                   per_cycle=[spend(1, peptide), spend(1, receptor), form(1, bound)])
    recover = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, peptide), form(1, receptor)])
    exchange = cycle(
        rate=coupling * bound * trimer * gtp,
        per_cycle=[spend(1, trimer), spend(1, gtp), form(1, active),
                   form(1, gdp), form(1, partner)], publish_extent=True,
    )


peptide = cell.stock(cytosol, "glp1_outside", U)
receptor = cell.stock(cytosol, "surface_glp1r", U)
bound = cell.stock(cytosol, "glp1_glp1r", U)
reaction = GlpReceptor(
    peptide=peptide,
    receptor=receptor,
    bound=bound,
    trimer=gs.trimer,
    active=gs.active,
    partner=partner,
    gtp=gtp,
    gdp=gdp,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    peptide: 0 * U,
    receptor: 0 * U,
    bound: 0 * U,
}
