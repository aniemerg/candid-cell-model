"""R-HSA-9837149, PMID 24746820. PMC11879112 supports preferential
binding to the polyadenylated end of MT-ND3 and improved stability.
Treat accessible 12S as a competing RNA by hypothesis. Assign no
12S nuclease action. Reuse the existing NSUN4/FASTKD5 allocation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_fastk import Nd6Protection, missing
from runs.contributions.l03_matrix_decay import enzyme, adp_m, phosphate
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l03_nsun4 import unmarked
from runs.contributions.l06_mterf4 import mature_large
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ND3Supply(Component):
    source = (
        "Borrow FASTK 1 T contact at unit pools and 0.05/T unbound "
        "message loss at unit degradosome. Treat protection as complete "
        "while bound. Assume both templates translate at the ND6 scale, "
        "with implicit energy. Count optional sets lacking both ND3 and "
        "ND6. Their order is accounting rather than assembly chronology."
    )
    factor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    awaiting_nd6: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * particle * factor,
                 per_cycle=[spend(1, particle), spend(1, factor), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, factor), form(1, particle)])
    translate = cycle(rate=activity * ssu * lsu * (free + bound) * precursor,
                      per_cycle=[spend(1, precursor), form(1, subunit)], publish_extent=True)
    incorporate = cycle(rate=joining * subunit * partners,
                        per_cycle=[spend(1, subunit), spend(1, partners), form(1, awaiting_nd6)])


factor, occupied, free, bound, fragments, subunit, partners = (
    cell.stock(matrix, name, U) for name in (
        "free_fastkd4", "fastkd4_12s", "poly_a_mt_nd3", "fastkd4_mt_nd3",
        "lost_nd3_message_equivalents", "new_mt_nd3_subunit", "complex_i_sets_awaiting_nd3_nd6",
    )
)
class Nd3Loss(Component):
    source = (
        "Q53R41 PMIDs 28238724 and 28335001. FASTKD1 and FASTKD4 "
        "have opposite effects on MT-ND3. Model a FASTKD1-dependent "
        "increase in exposure to matrix phosphorolysis for the free "
        "template only. No direct nuclease assignment. At unit Pi "
        "and enzyme keep 0.05/T with 1 U FASTKD1, half without it."
    )
    regulator: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(0.1 / (U * T), nonnegative=True)
    _exposure = 0.5 + regulator / (1 * U + regulator)
    digest = cycle(rate=k * nuclease * template * _exposure * pi / (1 * U + pi),
                   per_cycle=[spend(1, template), form(1, retired), spend(1, pi), form(1, adp)],
                   publish_extent=True)


regulator = cell.stock(matrix, "matrix_fastkd1", U)
# Disable the former lumped sink. Retain capture, release and shares.
protection = Nd6Protection(factor=factor, free=free, bound=bound, nuclease=enzyme,
                           fragments=fragments, decay=0 / (U * T)).named("fastkd4_nd3_protection")
supply = ND3Supply(factor=factor, particle=unmarked, occupied=occupied, free=free,
                   bound=bound, ssu=small, lsu=mature_large, precursor=material,
                   subunit=subunit, partners=partners, awaiting_nd6=missing)
# Q969Z0. TBRG4 is FASTKD4. Mathieson et al PMID 29449567
# Data 2 row 4803, two nondividing primary human hepatocyte
# half-lives (h). Use their arithmetic mean as a free-form proxy
# only. At a local illustrative 10 min/T there are 6 T per h.
# Bound sites remain protected and can delay effective retirement.
# The total 128000 copies per hepatocyte (PMID 35579278 EV2
# Tab3 row 7923) cannot specify the free fraction in U.
loss = 0.693147 / (((47.024 + 42.613) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    protection, supply,
    Nd3Loss(regulator=regulator, nuclease=enzyme, template=free, retired=fragments,
            pi=phosphate, adp=adp_m),
    synthesis(regulator, 0.05 * U / T, source="Assume balanced unit FASTKD1 delivery."),
    degradation(regulator, 0.05 / T, source="Borrow FASTKD3 effective lifetime."),
    synthesis(factor, loss * (1 * U), source="Balance unit matrix FASTKD4 supply."),
    degradation(factor, loss, source="Total TBRG4 half-life proxy for unbound form."),
)
# At equal ND3 input vary 12S and compare fragments. Free message +
# bound + fragments counts all RNA. Only intact copies drive synthesis.
start: dict[Stock, Quantity] = {
    factor: 1 * U, occupied: 0 * U, free: 0 * U, bound: 0 * U,
    fragments: 0 * U, subunit: 0 * U, partners: 0 * U,
}
# At equal initial factors compare transient withdrawal of synthesis
# over 20 T against the former 0.05/T loss assumption. Occupied
# plus bound plus free factor changes only by supply minus loss.
# Measure the effect on intact ND3 template and ND6 partner demand.
# At fixed regulator compare loss under 12S competition. Only
# the free template releases a terminal ADP, withholding that
# RNA from further ND3 synthesis and complex I recruitment.
start[regulator] = 1 * U


# FASTKD1 (UniProt Q53R41, GO:0000959) supplies the matrix pool read by Nd3Loss.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "FASTKD1", regulator, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
