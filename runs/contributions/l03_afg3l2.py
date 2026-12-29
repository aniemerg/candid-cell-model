"""Q9Y4W6 RHEA:13065. Select matrix-facing inner membrane AFG3L2
homohexamers. PMC6475807 studies MrpL32 recognition by a soluble
human protease construct. Extrapolate to mature MRPL32 production
by intact hexamers, without inferring a precise processing boundary.

CPX-10318 m-AAA protease, AFG3L2 variant (Complex Portal human table
line 1633, ECO:0005547): six AFG3L2 with six zinc. PMID 31327635 human
hexamer structure, PMID 38012514, R-HSA-8949663. AFG3L2 forms
homohexamers and also the mixed hexamers with SPG7, which cannot
assemble alone (Koppen et al., Mol Cell Biol 2007, human and mouse).
The hexamer is now built here from free mature AFG3L2 subunits, the
one stock that l03_spg7 also draws for its mixed particles. The
scarcer subunit limits each particle, and more SPG7 leaves fewer
homohexamers for MRPL32 maturation and orphan chain capture. Zinc is
counted as part of the mature subunit and is not debited.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mterf4 import immature
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProteolyticMaturation(Component):
    source = (
        "Use one ATP hydrolysis as a minimum bookkeeping cost per "
        "precursor, omitting additional motor cycles. Count released "
        "leader equivalents and buffer water and protons. Assume "
        "1 U ATP half response, unit-input 1/T processing at saturation "
        "and a 1 T mean assembly wait at unit scaffold."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    # R-HSA-9839149. Assume one precursor per hexamer and 1 T capture
    # at unit input. Occupancy excludes membrane clients until cleavage.
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * protease * precursor,
                    per_cycle=[spend(1, protease), spend(1, precursor), form(1, bound)],
                    publish_extent=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    process = cycle(
        rate=cleavage * bound * atp / (1 * U + atp),
        per_cycle=[spend(1, bound), form(1, protease), spend(1, atp), form(1, mature), form(1, leader),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )
    join = cycle(
        rate=joining * mature * scaffold,
        per_cycle=[spend(1, mature), spend(1, scaffold), form(1, assembled)], publish_extent=True,
    )


class HexamerAssembly(Component):
    source = (
        "Assumed. Six subunits per hexamer in one lumped step, second "
        "order in free subunit at 1/(U T), standing for a rate-limiting "
        "encounter followed by fast ring closure. Intermediates are not "
        "resolved and no dissociation of a closed ring is assumed."
    )
    subunit: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=joining * subunit * subunit,
                  per_cycle=[spend(6, subunit), form(1, hexamer)], publish_extent=True)


active, precursor, mature, leader, scaffold = (
    cell.stock(matrix, name, U) for name in (
        "afg3l2_hexamer", "pre_mrpl32", "free_mrpl32", "released_mrpl32_leaders",
        "pre_lsu_lacking_mrpl32",
    )
)
bound = cell.stock(matrix, "afg3l2_bound_pre_mrpl32", U)
route = ProteolyticMaturation(bound=bound, protease=active, precursor=precursor, mature=mature, leader=leader,
                              atp=atp_m, adp=adp_m, pi=phosphate, scaffold=scaffold,
                              assembled=immature)
# PMID 29449567 Data 2 row 121, nondividing human hepatocyte
# half-lives 147.709 and 162.021 h. Borrow mean for intact hexamer
# turnover under a local 10 min/T assumption.
loss = 0.693147 / (154.865 * 6 * T)
# Niu PMID 35579278 EV2 Tab3 row 10373: 7.09e5 AFG3L2 copies per
# primary hepatocyte, at most 1.2e5 homohexamers. Not mapped to U.
subunit = cell.stock(matrix, "free_mature_afg3l2", U)
# Rest point, arithmetic in U and T. Homohexamer loss 7.4597e-4/T at
# 1 U needs 7.4597e-4 U/T of rings, so free subunit rests at its square
# root, 0.0273 U. Mixed particles in l03_spg7 lose 1.9524e-3/T at
# 0.2 U and need 3.905e-4 U/T. Supply is six per homohexamer, three
# per mixed particle and the free loss: 4.4758e-3 + 1.1714e-3 +
# 1.3656e-3 = 7.0129e-3 U/T. Replaces a direct hexamer supply.
# Absorbs translation, import and the two maturation cuts.
parts: tuple[Component, ...] = (
    route,
    HexamerAssembly(subunit=subunit, hexamer=active).named("l03_afg3l2_hexamer_assembly"),
    Access(pool=subunit).named("free_mature_afg3l2_access"),
    synthesis(subunit, 0.0070129 * U / T, source="Balance 1 U homohexamers and 0.2 U mixed particles."),
    degradation(subunit, 0.05 / T, source="Assumed 20 T mean life of an unassembled subunit."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Replace initial immature LSU with one scaffold and precursor.
# Vary active protease and compare MTERF4 delivery. Released leaders
# equal remaining free mature L32 plus cumulative incorporation.
start: dict[Stock, Quantity] = {
    bound: 0 * U, active: 1 * U, precursor: 0 * U, mature: 0 * U, leader: 0 * U, scaffold: 0 * U,
    subunit: 0.0273 * U,
}
