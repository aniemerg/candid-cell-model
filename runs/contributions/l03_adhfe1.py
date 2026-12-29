"""Q8IWW8, PMID 16435184. Human liver extract assayed with
gamma-hydroxybutyrate and 2-ketoglutarate. Apply apparent Km values
0.17 and 1.2 mM respectively to this reaction only. The distinct
(S)-3-hydroxybutyrate reaction in RHEA:23048 makes acetoacetate.
Keep D-2HG separate from the L-2HG dehydrogenase substrate.

RC-6808504. The Reactome complex for this enzyme, listed there under
the ADH1L2 name, is a tetramer with an iron per subunit. The active
pool here was supplied as finished enzyme, so neither the subunits nor
their iron could limit it. It is now assembled from four chains of one
free matrix pool, each of which takes a ferrous iron from the pool of
l01_niaufx before it can join, so this transhydrogenase competes with
cluster assembly and frataxin for iron. The iron stays with the chain
and leaves with the enzyme. Whether a chain can fold without the metal
is not resolved; here it simply waits.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from cellmodel import move
from runs.contributions.l01_abat import ssa
from runs.contributions.l01_niaufx import iron
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyacidTransfer(Component):
    source = (
        "Use an illustrative fixed-volume scale of 1 mM per U of each "
        "free substrate. Assume separable saturation and active site "
        "turnover of 1/T for 0.25 U/T at both half points and 1 U "
        "enzyme. Extract-specific activity cannot set absolute enzyme "
        "turnover here. Restrict to initial forward flux with low products."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    kg = parameter(1.2 * U, nonnegative=True)
    kh = parameter(0.17 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * hydroxy / (kh + hydroxy) * keto / (kg + keto),
        per_cycle=[spend(1, hydroxy), spend(1, keto), form(1, aldehyde), form(1, reduced)],
        publish_extent=True,
    )


class IronLoading(Component):
    """A new chain takes one ferrous iron before it can join a tetramer."""

    source = (
        "One iron per subunit from the Reactome complex. Assume 1/(U T) "
        "uptake, the dilute metal-loading slope l03_nt5m and l03_mpp_zinc "
        "use, and no release. No measured affinity for this site."
    )
    apo: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    uptake = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=uptake * apo * metal,
                 per_cycle=[move(1, apo, loaded), spend(1, metal)], publish_extent=True)


class TetramerAssembly(Component):
    """Four loaded chains make one working tetramer."""

    source = (
        "Four subunits per complex. Collapse pairing and dimer pairing "
        "into one step second order in loaded chains at 1/(U T), as for "
        "the other matrix tetramers in this cell, with no dissociation. "
        "Each unit keeps the turnover earlier assigned to 1 U of enzyme."
    )
    chain: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * chain * chain,
                 per_cycle=[spend(4, chain), form(1, assembled)], publish_extent=True)


apo = cell.stock(matrix, "apo_adhfe1_chain", U)
loaded_chain = cell.stock(matrix, "iron_loaded_adhfe1_chain", U)
active = cell.stock(matrix, "active_adhfe1", U)
hydroxy = cell.stock(matrix, "4_hydroxybutyrate", U)
reduced = cell.stock(matrix, "d_2_hydroxyglutarate", U)
route = HydroxyacidTransfer(enzyme=active, hydroxy=hydroxy, keto=alpha_ketoglutarate,
                            aldehyde=ssa, reduced=reduced)
parts: tuple[Component, ...] = (
    route,
    IronLoading(apo=apo, metal=iron, loaded=loaded_chain).named("l03_adhfe1_iron_loading"),
    TetramerAssembly(chain=loaded_chain, assembled=active).named("l03_adhfe1_tetramer_assembly"),
    Access(pool=apo).named("l03_apo_adhfe1_chain_access"),
    Access(pool=loaded_chain).named("l03_loaded_adhfe1_chain_access"),
    synthesis(
        apo, 0.2112 * U / T,
        source=(
            "Effective matrix delivery of metal-free chains. Balances 1 U "
            "of tetramer, four chains per unit at 0.05/T, plus 0.05/T loss "
            "of the 0.2236 U loaded pool. No ADHFE1 row in the hepatocyte "
            "tables, so the 20 T ALDH5A1 lifetime is kept."
        ),
    ),
    degradation(apo, 0.05 / T, source="Assume free chains share the assembled lifetime."),
    degradation(loaded_chain, 0.05 / T, source="Assume loaded chains share the assembled lifetime."),
    degradation(active, 0.05 / T, source="Borrow ALDH5A1 lifetime of 20 T."),
)
# At equal GABA input vary the 4-carbon pulse. ABAT loses access
# to 2-KG while ALDH5A1 gains SSA. Each D-2HG formed accounts for
# one SSA supplied without consuming a free pyridine nucleotide.
# Loaded chains rest where joining 0.2236**2 equals tetramer loss 0.05 U/T;
# metal-free chains clear quickly at 1 U iron, so they rest near 0.0112 U.
start: dict[Stock, Quantity] = {
    active: 1 * U, hydroxy: 0 * U, reduced: 0 * U,
    apo: 0.0112 * U, loaded_chain: 0.2236 * U,
}
