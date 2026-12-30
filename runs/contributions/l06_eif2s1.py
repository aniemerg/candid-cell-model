"""Substitute free subunits for the preassembled alpha-gamma pulse.
At matched beta compare alpha supply against downstream eIF2 exchange
and template initiation. Count one alpha and one GTP-bearing gamma per
pair and per newly assembled ready trimer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l06_eif2s3 import alpha_gamma
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TranslationFactorPair(Component):
    source = (
        "P05198 GO:0005850, PMID 23063529 identifies gamma as eIF2 core. "
        "Resolve an optional alpha-first assembly order with one GTP on "
        "gamma before beta joins. Other eIF2 trimer pools unchanged. "
        "Assume 1 T loading at 1 U GTP, then 1 T capture at 0.125 U "
        "partner as for beta recruitment. Allow 3/T free subunit exits. "
        "The two hepatocyte half-lives from PMID 29449567 are gene-level "
        "hours, not measurements of free alpha lifetime on this scale."
    )
    alpha: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    alphas = share(alpha, capacity=ceiling * alpha, grant=proportional)
    gammas = share(gamma, capacity=ceiling * gamma, grant=proportional)
    # O75794 PMID 35031321 and 37507029. Human CDC123 binds gamma.
    # Pool ATP occupancy and gamma capture, releasing the chaperone on
    # alpha joining. Return ATP intact because hydrolysis is unresolved.
    # Assume GTP loads during this residence. Match beta recruitment at
    # unit ATP. Hold one chaperone and ATP in both intermediate states.
    chaperones = share(chaperone, capacity=ceiling * chaperone, grant=proportional)
    engagement = parameter(8 / (U * U * T), nonnegative=True)
    capture = cycle(rate=engagement * gamma * atp * chaperone,
                    per_cycle=[move(1, gamma, captured), spend(1, atp), spend(1, chaperone)])
    loading = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(8 / (U * T), nonnegative=True)
    load = cycle(rate=loading * captured * nucleotide,
                 per_cycle=[move(1, captured, loaded), spend(1, nucleotide)])
    assemble = cycle(rate=binding * alpha * loaded,
                     per_cycle=[move(1, loaded, pair), spend(1, alpha), form(1, chaperone), form(1, atp)], publish_extent=True)


alpha = cell.stock(cytosol, "free_eif2s1", U)
gamma = cell.stock(cytosol, "free_eif2s3", U)
loaded = cell.stock(cytosol, "cdc123_atp_eif2s3_gtp", U)
chaperone = cell.stock(cytosol, "available_cdc123", U)
captured = cell.stock(cytosol, "cdc123_atp_eif2s3", U)
assembly = TranslationFactorPair(alpha=alpha, gamma=gamma, nucleotide=gtp,
                                 loaded=loaded, pair=alpha_gamma,
                                 chaperone=chaperone, captured=captured, atp=atp_c)
parts: tuple[Component, ...] = (assembly,
    # Niu PMID 35579278 hepatocyte total ratio 24200:289000 applied
    # provisionally to 0.125 U eIF2. Free fraction unknown.
    synthesis(chaperone, 0.000525 * U / T, source="Balance 0.0105 U free CDC123 when idle."),
    degradation(chaperone, 0.05 / T, source="Borrow unassembled subunit loss."),
    *(
    rule for subunit in (alpha, gamma) for rule in (
        synthesis(subunit, 0 * U / T, source="Optional free subunit cohort."),
        degradation(subunit, 0.05 / T, source="Assume 20 T unassembled lifetime."),
    )
))
start: dict[Stock, Quantity] = {chaperone: 0.0105 * U, captured: 0 * U, alpha: 0 * U, gamma: 0 * U, loaded: 0 * U}


# CDC123 (UniProt O75794, GO:0000287) supplies the cytosol pool read by
# TranslationFactorPair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CDC123", chaperone, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# EIF2S1 (UniProt P05198, GO:0003743) supplies the cytosol pool read by
# TranslationFactorPair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_eif2s1 = expression_sources.replace_supply(
    parts, "EIF2S1", alpha, route="rapid", existing_message=True,
)
parts = expression_birth_eif2s1.parts
start.update(expression_birth_eif2s1.start)
