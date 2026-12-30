"""Does cytosolic repair spare proteasome capacity at a thioredoxin cost?

R03 Q9UJ68 GO:0008113, RHEA:14217 and GO:0005829. PMID 11010965
reports preferential 20S degradation of methionine-oxidized calmodulin
and protection after repair in vitro. Model a defined subset with one
accessible methionine-S-sulfoxide and negligible turnover after repair.
Exclude the R epimer and hold calcium conditions fixed. No extrapolation
of stereoisomer fractions, rate constants or endogenous protein damage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_txnrd1 as txn, l09_turnover as p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RepairChoice(Component):
    source = (
        "RHEA:14217. Spend one reduced thioredoxin per repaired target, "
        "leaving water implicit. Use the l09_turnover pooled core for "
        "damaged calmodulin. Assume equal encounter hazards at 1 U each "
        "of active enzyme, dithiol and free proteasome, borrowing the "
        "soluble capture rate of 0.5/(U T)."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    reduction = parameter(0.5 / (U * U * T), nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    repair = cycle(
        rate=reduction * enzyme * damaged * donor,
        per_cycle=[spend(1, damaged), spend(1, donor), form(1, repaired), form(1, spent)],
        publish_extent=True,
    )
    commit = cycle(
        rate=encounter * damaged * core,
        per_cycle=[spend(1, damaged), spend(1, core), form(1, bound)],
        publish_extent=True,
    )


msra = cell.stock(cytosol, "active_msra", U)
damaged = cell.stock(cytosol, "calmodulin_met_s_sulfoxide", U)
repaired = cell.stock(cytosol, "repaired_calmodulin", U)
bound = cell.stock(cytosol, "proteasome_calmodulin", U)
products = cell.stock(cytosol, "calmodulin_peptide_equivalents", U)
choice = RepairChoice(enzyme=msra, damaged=damaged, repaired=repaired, donor=txn.reduced,
                      spent=txn.oxidized, core=p.free, bound=bound)
processing = p.Process(bound=bound, free=p.free, products=products).named("process_calmodulin")
parts: tuple[Component, ...] = (
    choice, processing, p.Access(pool=damaged).named("calmodulin_fates"),
    # l05_catalase allocates the shared reduced thioredoxin pool.
    synthesis(msra, 0.1 * U / T, source="Assumed arrival maintains 1 U cytosolic MSRA."),
    degradation(msra, 0.1 / T, source="Use the 10 T lifetime of the TXNRD1 scenario."),
)
# Supply equal positive NADPH and damaged pulses and compare repair on/off.
# Damaged + repaired + bound + products tracks the pulse. Include bound in
# proteasome accounting and retain both thioredoxin forms in the donor total.
start: dict[Stock, Quantity] = {
    msra: 1 * U, damaged: 0 * U, repaired: 0 * U, bound: 0 * U, products: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_msra = measured_lifetime("MSRA", msra)
parts = life_msra.renew(parts)
start.update(life_msra.start)
