"""Q86YW7. Does subunit pairing gate access to surface TSHR?

PMID 12045258 supports human GPHA2:GPHB5 heterodimers activating
TSHR and a cAMP response. Use reversible exchange of already secreted
subunits as a limiting case. Do not infer the compartment of initial
pairing or activity of isolated chains. Assume only mobile lateral
TSHR is accessible in this pulse, awaiting ligand release before
SCRIB association or uptake. No TSH or TRH receptor input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l05_glp1r import GlpReceptor, gs, partner, gtp, gdp
from runs.contributions.l06_tshr import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThyrostimulinPair(ProteoglycanRetention):
    source = "Assume 1/(U T) assembly and 2 T dimer residence, matching SCRIB recruitment."


class TSHRSignal(GlpReceptor):
    source = (
        "One heterodimer per accessible receptor unit. Borrow GLP1R "
        "unit association, 1 T residence and unit Gs exchange. "
        "Use existing alpha hydrolysis, reassociation and cyclase."
    )


alpha, beta, paired, bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_gpha2", "outside_gphb5", "outside_thyrostimulin", "surface_tshr_thyrostimulin",
))
parts: tuple[Component, ...] = (
    Access(pool=paired).named("thyrostimulin_access"),
    ThyrostimulinPair(core=alpha, partner=beta, bound=paired, off=0.5 / T),
    TSHRSignal(peptide=paired, receptor=surface, bound=bound, trimer=gs.trimer,
               active=gs.active, partner=partner, gtp=gtp, gdp=gdp),
)
# Vary GPHB5 at fixed GPHA2, receptor and Gs. Compare cyclic AMP
# and SCRIB retention. Paired and bound contain one of each chain,
# bound adds one receptor, and each exchange liberates one GDP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
