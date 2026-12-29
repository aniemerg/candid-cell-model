"""One GABA shunt pulse connects taurine-carrier uptake to matrix redox.

P80404 352458 (TAS matrix), RHEA:23352. Every transferred amino group
passes through the aminated enzyme before entering shared glutamate.
GABA carbons pass to semialdehyde and then succinate. Compare ABAT and
ALDH5A1 extents at equal GABA supply while varying matrix oxoglutarate.

R-HSA-9653545 ALDH5A1 tetramer, with R-HSA-888548. PMID 19300440,
recombinant human enzyme: a homotetramer. Semialdehyde oxidation and
the redox switch of l09_aldh5a1_redox both act on the assembled
enzyme, so the active unit is now built from four imported chains
instead of being supplied whole. Chain supply then limits succinate
and NADH from the shunt, more steeply than in proportion, and leaves
semialdehyde for ABAT reversal. No free-chain activity is assumed.
Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l08_taut import inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AminoTransfer(Component):
    source = (
        "PMID 2631156, human hair follicle homogenate, ping-pong kinetics "
        "with extrapolated Km 1.02 mM GABA and 0.45 mM alpha-ketoglutarate. "
        "Borrow sequential half-reactions only. Assume a forward pulse, "
        "PLP retained and no other amino donors. Lump matrix entry into "
        "one transit per T without assigning a carrier."
    )
    cyt: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    ssa: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    # At 1 U each substrate, two 1 T steps give 0.5 cycles/T per site.
    entry = parameter(1 / T, nonnegative=True)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(plp, capacity=ceiling * plp, grant=proportional)
    deliver = flow(source=cyt, target=gaba, rate=entry * cyt)
    accept = cycle(
        rate=first * plp * gaba,
        per_cycle=[spend(1, plp), spend(1, gaba), form(1, pmp), form(1, ssa)],
        publish_extent=True,
    )
    donate = cycle(
        rate=second * pmp * keto,
        per_cycle=[spend(1, pmp), spend(1, keto), form(1, plp), form(1, glu)],
        publish_extent=True,
    )


class SemialdehydeOxidation(Component):
    source = (
        "PMID 656447, human brain succinate semialdehyde dehydrogenase "
        "Km 2-3.7 micromolar aldehyde and 16-18.5 micromolar NAD+. "
        "Assume independent saturation and borrow a fivefold affinity "
        "scale difference. Set reference NAD half-saturation at 1 U "
        "and maximal turnover twice ABAT's unit-input rate. Buffer water "
        "and protons, without fitting absolute concentrations."
    )
    enzyme: Stock = reads_amount(U)
    ssa: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    k_ssa = parameter(0.2 * U, within=(0.001, 1000))
    k_nad = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    # l09_aldh5a1_redox closes active enzyme beside its retirement. One policy, here.
    ceiling = parameter(2 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    oxidize = cycle(
        rate=activity * enzyme * ssa / (k_ssa + ssa) * oxidized / (k_nad + oxidized),
        per_cycle=[spend(1, ssa), spend(1, oxidized), form(1, reduced), form(1, product)],
        publish_extent=True,
    )


gaba = cell.stock(matrix, "gaba", U)
plp = cell.stock(matrix, "abat_plp", U)
pmp = cell.stock(matrix, "abat_pmp", U)
ssa = cell.stock(matrix, "succinate_semialdehyde", U)
aldh = cell.stock(matrix, "active_aldh5a1", U)
transfer = AminoTransfer(
    cyt=inside, gaba=gaba, plp=plp, pmp=pmp, keto=alpha_ketoglutarate, ssa=ssa, glu=glutamate,
)
oxidation = SemialdehydeOxidation(
    enzyme=aldh, ssa=ssa, oxidized=nad, reduced=nadh, product=succinate,
)
# Assume slow replacement at the EARS2 scale. Only resting PLP sites retire.
# ALDH5A1 loss, measured elsewhere and borrowed: PMID 29449567 Data 2 row 185,
# nondividing primary human hepatocytes, half-lives 243.466 and 304.329 h
# (gene-level match). Mean 273.9 h at the local 10 min/T. This replaces an
# assumed 20 T lifetime. PMID 35579278 EV2 Tab3 row 4578 counts 1.83e6 total
# copies per hepatocyte. The unit active pool is not mapped to that count.
aldh_loss = 0.693147 / (273.9 * 6 * T)


class Tetramerization(Component):
    source = (
        "Assumed. Four chains per tetramer in one lumped step, second "
        "order in free chain at 1/(U T), a rate-limiting encounter "
        "followed by fast closure. No dissociation of a closed "
        "tetramer. Dimer intermediates are not resolved."
    )
    chain: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=joining * chain * chain,
                  per_cycle=[spend(4, chain), form(1, tetramer)], publish_extent=True)


# Rest point, arithmetic in U and T. Tetramer loss 4.21776e-4/T at
# 1 U needs that many U/T of tetramers, so free chain rests at its
# square root, 0.0205372 U. Supply is four per tetramer plus an
# assumed 0.05/T free chain loss: 0.0016871 + 0.0010269 = 0.002714
# U/T. Replaces the direct supply of active enzyme. Absorbs
# translation, import and processing. No Translation makes ALDH5A1.
chain = cell.stock(matrix, "free_aldh5a1_chain", U)
parts: tuple[Component, ...] = (
    transfer, oxidation,
    synthesis(plp, 0.05 * U / T, source="Assume matrix delivery of PLP-loaded sites."),
    degradation(plp, 0.05 / T, source="Assume 20 T mean resting lifetime."),
    Tetramerization(chain=chain, tetramer=aldh).named("l03b_aldh5a1_tetramer_assembly"),
    Access(pool=chain).named("l03b_free_aldh5a1_chain_access"),
    synthesis(chain, 0.002714 * U / T, source="Balance 1 U tetramers and free chain loss."),
    degradation(chain, 0.05 / T, source="Assumed 20 T mean life of an unassembled chain."),
    degradation(aldh, aldh_loss, source="Hepatocyte half-life proxy, PMID 29449567, see above."),
)
# Unit synthetic active stocks, before incoming substrate.
start: dict[Stock, Quantity] = {
    gaba: 0 * U, plp: 1 * U, pmp: 0 * U, ssa: 0 * U, aldh: 1 * U, chain: 0.0205372 * U,
}
