"""Supply the apo MCC dodecamer that HLCS biotinylates.

R-HSA-3076905's sibling R-HSA-2993799 names 6xMCCC1:6xMCCC2 as the
substrate HLCS loads, so the partner limiting that transfer is the
assembled dodecamer and not a free MCCC1 chain. l03_hlcs_mcc already
owns the transfer and declares the apo site pool, but starts it at zero
with no producer, so its attach cycle could never run and the active
sites in l03_methylcrotonyl were instead created already biotinylated.
Build the missing assembly from free MCCC1 (Q96RQ3) and MCCC2 (Q9HCC0)
chain equivalents in the matrix and let the biotinylated product carry
the leucine C5 branch, where l03_methylcrotonyl spends bicarbonate and
matrix ATP and hands 3-methylglutaconyl-CoA to l06_auh. The direct
synthesis of active sites is removed there in the same change, so one
owner supplies them: assembly followed by HLCS transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_hlcs_mcc import apo
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MccAssembly(Component):
    source = (
        "Borrow the staged scheme and the synthetic 1 T stage waits from "
        "l03_pccb, which pools the same alpha6beta6 carboxylase geometry. "
        "PMID 22158123 (Huang, Ge, Zhou and Tong, Nature 481:219, 750 kDa "
        "crystal structure plus a 12 angstrom EM reconstruction) resolves a "
        "central beta6 cylinder with three alpha chains at each end; that "
        "structure is Pseudomonas aeruginosa MCC, so the architecture is "
        "borrowed and only the 6:6 human stoichiometry of R-HSA-2993799 is "
        "asserted here. Chain equivalents are continuous, so pairing and "
        "dimer clustering are first-order transfers rather than resolved "
        "intermediates. One finished dodecamer exposes six unbiotinylated "
        "MCCC1 carrier domains, which is the site unit l03_hlcs_mcc and "
        "l03_methylcrotonyl count. Assembly order is hypothetical: no human "
        "measurement separates core formation from alpha recruitment."
    )
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    pairing = parameter(1 / T, nonnegative=True)
    clustering = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (6 * U * T), nonnegative=True)
    pair = cycle(rate=pairing * beta * 0.5, per_cycle=[spend(2, beta), form(1, dimer)])
    cluster = cycle(rate=clustering * dimer * (1 / 3), per_cycle=[spend(3, dimer), form(1, core)])
    complete = cycle(
        rate=binding * core * alpha,
        per_cycle=[spend(1, core), spend(6, alpha), form(6, apo)],
        publish_extent=True,
    )


alpha = cell.stock(matrix, "free_apo_mccc1", U)
beta = cell.stock(matrix, "free_mccc2", U)
dimer = cell.stock(matrix, "mccc2_dimer", U)
core = cell.stock(matrix, "mccc2_hexamer", U)
assembly = MccAssembly(beta=beta, dimer=dimer, core=core, alpha=alpha, apo=apo)
# Measured non-dividing primary human hepatocyte half-lives, two
# replicates each, PMID 29449567 Data 2: MCCC1 135.682 and 143.344 h
# (row 2583), MCCC2 237.77 and 240.522 h (row 2584). Gene level, so the
# figure reports the bulk pool, which is mostly assembled enzyme; it is
# borrowed here for the free chain. l03_methylcrotonyl already retires
# assembled sites with the same MCCC1 mean, at 10 min per T.
alpha_loss = 0.693147 / (139.513 * 6 * T)
beta_loss = 0.693147 / (239.146 * 6 * T)
parts: tuple[Component, ...] = (
    assembly,
    # Assumed effective delivery: nuclear-encoded MCCC1 and MCCC2 are
    # translated in the cytosol and imported, and neither process is
    # modelled, so one rate absorbs transcription, translation, import
    # and presequence cleavage. 0.001 U/T just covers the measured loss
    # of one U of assembled biotinylated sites (8.28e-4 U/T) with a
    # margin for free-chain turnover, matching the 1 U of active sites
    # l03_methylcrotonyl starts with. Equal rates hold the 1:1 chain
    # ratio the dodecamer needs; MCCC2 was not in the cited copy table,
    # so no measured ratio is available. Replaceable.
    synthesis(alpha, 0.001 * U / T, source="Assumed effective matrix delivery of imported MCCC1."),
    synthesis(beta, 0.001 * U / T, source="Assumed effective matrix delivery of imported MCCC2, chain matched."),
    degradation(alpha, alpha_loss, source="Measured hepatocyte MCCC1 half-life, PMID 29449567 row 2583."),
    degradation(beta, beta_loss, source="Measured hepatocyte MCCC2 half-life, PMID 29449567 row 2584."),
)
# Chain supply is not the scarce input. Primary human hepatocyte copies
# per cell, median of 3, PMID 35579278 EV2 Tab3: MCCC1 6.65e+05 (row
# 8342) against HLCS 3.89e+04 (row 4537), about 17 alpha chains per
# ligase, with no compartment fraction, ploidy or copies-per-U mapping.
# So the step stays limited by HLCS-bound biotinyl-AMP from l03_hlcs,
# which PC and PCCA draw on through the shared hlcs_biotin_access
# policy, and behind that by matrix biotin from l03_biotin_entry and
# l03_matrix_btd. Withholding MCCC2 holds free alpha unassembled and
# blocks biotinylation even at replete biotin; withholding biotin
# leaves apo dodecamers waiting. Either way l03_methylcrotonyl loses
# active sites and the C5 units from l08_ivd stay free or go to GLYAT
# conjugation instead of the AUH and HMGCL route. Implemented without
# execution: no run has exercised this.
# Chain accounting: free, dimer, core, apo and active weight beta by
# 1, 2, 6, 6 and 6, and alpha by 1, 0, 0, 1 and 1.
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 0 * U, dimer: 0 * U, core: 0 * U}

parts = (*parts, *shared_draws(alpha, beta))
