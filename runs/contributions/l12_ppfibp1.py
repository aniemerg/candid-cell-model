"""Q86W92, PMID 9624153 and doi:10.7554/eLife.18124 Fig 4.
Model one effective alpha1:beta1 liprin pair per cortical site,
with talin-bound KANK1 recruiting via liprin-beta1. Replace some
preloaded l08_kank1.open_site by the corresponding free partners.
Compare CLASP2 recruitment and beta1 tail engagement at limiting
talin. Count one talin and KANK1 in docked and every assembled site
including tethered and REEP2-held tracks. Mature sites retain both
liprins across track exchange. Actual cluster sizes unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_kank1 import open_site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalPair(BAF45Binding):
    source = (
        "Assume one accessible binding unit on each partner and "
        "a distinct talin recruitment pool drawn from free talin. "
        "Borrow KANK1 1 T unit encounters and 2 T residence."
    )


class SiteCompletion(Component):
    source = (
        "Assume 1/(U T) capture as for pairing and stable "
        "incorporation on the track exchange timescale. "
        "Keep ELKS and other clustering partners permissive."
    )
    pair: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * pair * docked,
                     per_cycle=[move(1, docked, site), spend(1, pair)], publish_extent=True)


alpha, beta, pair, kank, docked = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_ppfia1", "free_ppfibp1", "liprin_alpha1_beta1", "free_kank1", "talin_kank1")
)
parts: tuple[Component, ...] = (
    CorticalPair(scaffold=alpha, partner=beta, assembled=pair).named("liprin_pairing"),
    CorticalPair(scaffold=talin, partner=kank, assembled=docked).named("kank1_talin_binding"),
    SiteCompletion(pair=pair, docked=docked, site=open_site),
    *(Access(pool=s).named(f"liprin_assembly_access_{i}") for i, s in enumerate((beta, pair, docked))),
    synthesis(beta, 0 * U / T, source="Optional PPFIBP1 supply alongside stable partners."),
    degradation(beta, 0.05 / T, source="Assume 20 T lifetime. Liver hours do not fix cortical rates."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# PPFIBP1 (UniProt Q86W92, GO:0045296) supplies the cytosol pool read by CorticalPair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ppfibp1 = measured_lifetime("PPFIBP1", beta)
parts = life_ppfibp1.renew(parts)
start.update(life_ppfibp1.start)
expression_birth = expression_sources.replace_supply(
    parts, "PPFIBP1", life_ppfibp1.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
