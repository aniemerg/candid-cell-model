"""Human-GEM MAR03146 and human R-HSA-77346. Choose MCAD,
ECHS1 and HADH up to 3-oxodecanoyl-CoA. Select HADHB thiolysis
in assembled matrix-facing trifunctional protein. PMC6142257
supports two HADHA and two HADHB per tetramer. Count active
beta sites in intact particles. Assume rapid import and processing
of the CLUH product. Do not duplicate existing matrix enzymes.

CPX-6245 mitochondrial trifunctional enzyme (Complex Portal human
table line 776, ECO:0000353): two HADHA P40939 and two HADHB P55084.
PMID 29915090 human structure, R-HSA-77267. Before this change HADHB
had no source, so no particle could form without a scenario input, and
imported HADHA accumulated without limit. HADHB now has its own supply
and both unassembled chains are lost quickly. Patient cells with a
defect in either gene lose both chains (Ushikubo et al., Am J Hum
Genet 1996), which supports assembly as the stabilizing step. The
scarcer chain limits assembled sites, and those sites drive long-chain
hydration, oxidation and thiolysis in l03_long_chain and its users.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l03_acads as ref
from runs.contributions.l04_cluh import precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_etf import octanoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrifunctionalAssembly(Component):
    source = (
        "Assume permissive import and delivery in one T. Lump "
        "subunit pairing with tetramer formation. At two U of "
        "each chain request one particle per T."
    )
    precursor: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    k = parameter(0.25 / (U * T), nonnegative=True)
    deliver = flow(source=precursor, target=alpha, rate=transit * precursor, publish_total=True)
    build = cycle(rate=k * alpha * beta,
                  per_cycle=[spend(2, alpha), spend(2, beta), form(2, sites)], publish_extent=True)


class DecanoylEntry(ref.ETFReduction):
    source = "Borrow C8 dilute MCAD transfer to two one-electron ETF acceptors."


class DecanoylOxidation(ref.MediumChainOxidation):
    source = "Borrow C6 ECHS1 and HADH rates for C10 with 3S intermediate."


class DecanoylCleavage(ref.Thiolysis):
    source = "HADHB sites. Borrow C8 cleavage coefficient. c8 and c6 labels denote C10 and C8 here."


alpha, beta, sites, c10, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "imported_hadha", "imported_hadhb", "assembled_hadhb_sites", "decanoyl_coa",
        "trans_2_decenoyl_coa", "hydroxydecanoyl_coa_3s", "oxodecanoyl_coa_3",
    )
)
# Mathieson PMID 29449567 Data 2 row 1943 nondividing human
# hepatocytes mean 134.557 and 142.786 h for shorter-lived HADHA.
# Borrow for intact tetramer retirement at local 10 min/T.
# Row 1944 gives HADHB 296.697 and 318.272 h in the same cells. The
# particle is retired at the shorter HADHA value.
loss = 0.693147 / (138.6715 * 6 * T)
parts: tuple[Component, ...] = (
    TrifunctionalAssembly(precursor=precursor, alpha=alpha, beta=beta, sites=sites),
    DecanoylEntry(active=ref.mcad, donor=c10, enoyl=enoyl, oxidized=ref.oxidized, radical=ref.radical),
    DecanoylOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl, hydroxy=hydroxy,
                      keto=keto, oxidized=ref.nad, reduced=ref.nadh),
    DecanoylCleavage(enzyme=sites, c8=keto, free=ref.coa, c6=octanoyl, c2=ref.acetyl_coa),
    degradation(sites, loss, source="HADHA lifetime proxy above."),
    # Assumed. Supplies one beta chain per site lost from 1 U, so beta
    # limits sites near 1 U while CLUH output keeps alpha in excess.
    # Absorbs HADHB translation and import. No Translation makes HADHB.
    synthesis(beta, loss * (1 * U), source="Balance 1 U assembled sites if every beta chain assembles."),
    # Assumed 20 T mean life for chains not yet in a particle, about
    # sixty times shorter than the measured value for the total pool.
    *(degradation(chain, 0.05 / T, source="Unassembled chain, assumed fast loss.") for chain in (alpha, beta)),
    Access(pool=alpha).named("imported_hadha_access"),
    Access(pool=beta).named("imported_hadhb_access"),
)
# Vary CLUH or beta supply at fixed C10. Which chain limits is set by
# these supplies and is not a prediction. Each turn consumes free CoA
# and gives MCAD one C8 ester plus one C2 ester for citrate synthase.
# Sites start at the 1 U the beta supply balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, c10, enoyl, hydroxy, keto)}
start[sites] = 1 * U
