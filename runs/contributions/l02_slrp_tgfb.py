"""R-HSA-2327886. PMID 8093006 reports two affinity ranges for
recombinant human proteoglycan cores and weaker binding with native
glycans. Select one accessible lower-affinity contact per free core.
Borrow 100 nM within the reported 50–200 nM range for mature beta2
and beta3 dimers. This is not isoform-resolved affinity evidence.
Assume 100 nM/U, 1/(U T) association and thus 1/T dissociation.

Compare collagen VI occupancy at fixed proteoglycan supply. Treat
the bound cores as unavailable for recruitment over their residence,
without asserting overlapping epitopes. Omit latent ligands and any
inference about receptor signaling. Count each ligand in free and
both complex states, each core across ligand and matrix partners.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_bgn import bgn
from runs.contributions.l02_dcn import dcn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixGrowthFactor(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    biglycan: Stock = reads_amount(U)
    decorin: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)
    bind_bgn = cycle(rate=capture * ligand * biglycan,
                     per_cycle=[move(1, ligand, first), spend(1, biglycan)], publish_extent=True)
    bind_dcn = cycle(rate=capture * ligand * decorin,
                     per_cycle=[move(1, ligand, second), spend(1, decorin)], publish_extent=True)
    free_bgn = cycle(rate=off * first, per_cycle=[move(1, first, ligand), form(1, biglycan)])
    free_dcn = cycle(rate=off * second, per_cycle=[move(1, second, ligand), form(1, decorin)])


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for isoform in ("tgfb2", "tgfb3"):
    ligand, first, second = states = tuple(
        cell.stock(cytosol, "matrix_" + isoform + "_" + state, U)
        for state in ("mature_dimer", "bgn", "dcn")
    )
    if isoform == "tgfb3":
        tgfb3 = ligand
    parts += (MatrixGrowthFactor(ligand=ligand, biglycan=bgn, decorin=dcn,
                                 first=first, second=second).named("slrp_" + isoform),)
    start.update({s: 0 * U for s in states})
