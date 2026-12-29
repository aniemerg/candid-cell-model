"""R-HSA-8850560. Can GDP-alpha availability change PDCL reuse?

PMID 15889144 supports PhLP release after gamma capture. Permit this
without alpha, as well as alpha-mediated displacement in the Reactome
model. Select the Go-compatible GNB1:GNG2 cohort from l12_gng2.
Pool lipid processing with surface delivery as there. Count GDP in
the resting alpha and trimer, with no nucleotide exchange on assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_gnb1 import paired
from runs.contributions.l02_gnb5 import pdcl
from runs.contributions.l11_gnao1 import partner, resting, trimer
from runs.contributions.l12_gng2 import paired as independent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GoDisplacement(Component):
    source = (
        "Assume 1 T alpha-independent release and 1 T buffered lipid "
        "processing with retained helper. Match Go binding 2/(U T) "
        "on arrival. Permit spontaneous membrane release at 1/T too."
    )
    nascent: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    routing = share(nascent, capacity=limit * nascent, grant=proportional)
    competition = share(membrane, capacity=limit * membrane, grant=proportional)
    early = cycle(rate=off * nascent, per_cycle=[move(1, nascent, dimer), form(1, helper)])
    arrive = cycle(rate=delivery * nascent, per_cycle=[move(1, nascent, membrane)])
    late = cycle(rate=off * membrane, per_cycle=[move(1, membrane, delivered), form(1, helper)])
    displace = cycle(rate=binding * membrane * alpha,
                     per_cycle=[move(1, membrane, trimer), spend(1, alpha), form(1, helper)],
                     publish_extent=True)



held = cell.stock(cytosol, "surface_pdcl_gnb1_gng2", U)
parts: tuple[Component, ...] = (
    GoDisplacement(nascent=paired, membrane=held, helper=pdcl, dimer=independent,
                   delivered=partner, alpha=resting, trimer=trimer),
)
# Compare GNB5 helper capture with and without resting alpha.
# Paired and held each retain one PDCL plus both dimer subunits.
start: dict[Stock, Quantity] = {held: 0 * U}
