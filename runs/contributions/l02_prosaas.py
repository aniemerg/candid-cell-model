"""Q9UHG2. ProSAAS holds trans-Golgi PC1, then caps amylin fibril ends.

PMID 10632593 (Fricker 2000): purified proSAAS inhibits prohormone
convertase 1 with an IC50 of 590 nM and does not inhibit PC2.
Overexpression in AtT-20 cells slows processing of endogenous
proopiomelanocortin. PMID 24042052 (Peinado 2013, in vitro and
Rin5f cells): proSAAS blocks fibrillation of human islet amyloid
polypeptide and its toxicity, and the amino-terminal region
matters. The IC50 is not mapped to U and no rate is reported.

Two clients along one secretory path. In the trans-Golgi a supplied
proSAAS cohort reversibly holds the active PC1 of l02_trh, taking
it from proTRH sorting, proGIP, AgRP, intestinal proglucagon and
ghrelin processing, which all read that enzyme. Unbound proSAAS
leaves with regulated secretion. Outside, it holds the amylin
fibril ends of l02_shlp2_iapp, in competition with SHLP2, so a held
end stops drawing monomeric amylin away from its receptors.
ProSAAS held on PC1 is not secreted, so each client limits the
other. Compare PC1-dependent products, free amylin and fibril mass
at matched precursor and seed pulses as proSAAS varies.

Assumed: full-length proSAAS on both clients, end capping as the
mode of fibrillation block as coded for SHLP2, and all rates.
Cleavage of proSAAS into its smaller peptides and their neuropeptide
activity are not represented. Lumenal and extracellular pools are
indexed under cytosol as in the owners. Supply is zero by default.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_shlp2_iapp import ends
from runs.contributions.l02_trh import pc1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProSaasRoute(Component):
    source = (
        "PMID 10632593 and 24042052. Assumed scales: unit 1/(U T) "
        "encounter with PC1 and a 5 T hold as for the 7B2 tail on PC2 "
        "in l02_scg5, 2 T regulated exit, and the SHLP2 end capping "
        "scales of 1/(U T) capture with a 10 T hold. One proSAAS per "
        "PC1 and per fibril end. PC1 and ends return unchanged."
    )
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.2 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    capping = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    inhibit = cycle(rate=capture * inside * enzyme,
                    per_cycle=[move(1, enzyme, held), spend(1, inside)], publish_extent=True)
    relieve = cycle(rate=escape * held,
                    per_cycle=[move(1, held, enzyme), form(1, inside)])
    secrete = cycle(rate=departure * inside, per_cycle=[move(1, inside, outside)],
                    publish_extent=True)
    block = cycle(rate=capping * outside * ends,
                  per_cycle=[move(1, ends, capped), spend(1, outside)], publish_extent=True)
    unblock = cycle(rate=off * capped,
                    per_cycle=[move(1, capped, ends), form(1, outside)])


inside, held, outside, capped = states = tuple(cell.stock(cytosol, name, U) for name in (
    "trans_golgi_prosaas", "trans_golgi_prosaas_pcsk1", "secreted_prosaas",
    "prosaas_capped_amylin_fibril_ends",
))
parts: tuple[Component, ...] = (
    synthesis(inside, 0 * U / T, source="Optional neuroendocrine proSAAS arrival at the trans-Golgi."),
    degradation(inside, 0.1 / T, source="Borrow the 10 T trans-Golgi PC1 lifetime."),
    degradation(outside, 0.1 / T, source="Assume the 10 T free lifetime used for SHLP2."),
    Access(pool=inside).named("l02b_trans_golgi_prosaas_access"),
    Access(pool=outside).named("l02b_secreted_prosaas_access"),
    ProSaasRoute(inside=inside, enzyme=pc1, held=held, outside=outside, ends=ends,
                 capped=capped).named("l02b_prosaas_route"),
)
# Held counts one proSAAS and one PC1. Capped counts one proSAAS and
# one fibril end. Free, SHLP2-capped and proSAAS-capped ends sum to
# the seeded end count.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
