"""Optional mitochondrial Glu and Leu(UUR) RNA cohorts, R-HSA-6787403.

Q9Y2Z2 773022 (contributes_to), 773027 and RHEA:83279. PMID 29390138
traced the methylene source and demonstrated human GTPBP3-MTO1 activity
in vitro. Count active complexes, with partner supply and flavin loading
implicit. Buffer water, protons and unspecified acceptor redox pair.
R-HSA-6787403 and doi:10.1038/s41467-026-71750-z distinguish
taurinomethyluridine in Leu(UUR) from its 2-thio derivative in Glu.
Assume Glu enters TRMU before sulfur addition, where direct charging
remains possible. Supply Leu with its mature ends before A58 marking.
These orders are illustrative, not exclusions on other RNA cohorts.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mthfd2l import methylene
from runs.contributions.l03_trmu import substrate as unthiolated
from runs.contributions.l03_trmt61b import trna as leu
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WobbleMaturation(Component):
    source = (
        "Q969Y2, PMID 33619562 Table 1. Purified mature human GTPBP3 "
        "hydrolysis at 37 C, pH 8 with potassium and magnesium: apparent "
        "GTP Km 9.5 micromolar and kcat 1.49/min. This is not turnover "
        "of coupled RNA modification. For a sensitivity scale alone set "
        "1 U matrix GTP to 9.5 micromolar at fixed volume, hence Kg=1 U. "
        "Use active complexes once, absorbing oligomerization. Assume "
        "unit half saturation of taurine, folate and pooled RNA. Pick "
        "4/T so one unit RNA alone retains the former 0.25 U/T at "
        "unit inputs. Equal RNA affinity and productive coupling assumed."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    leu_precursor: Stock = reads_amount(U)
    leu_ready: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    amino_access = share(amino, capacity=limit * amino, grant=proportional)
    folate = share(donor, capacity=limit * donor, grant=proportional)
    guanine = share(fuel, capacity=limit * fuel, grant=proportional)
    kg = parameter(1 * U, nonnegative=True)
    activity = parameter(4 / T, nonnegative=True)
    _shared = (
        activity * enzyme * fuel / (kg + fuel)
        * donor / (1 * U + donor) * amino / (1 * U + amino)
        / (1 * U + precursor + leu_precursor)
    )
    modify = cycle(
        rate=_shared * precursor,
        per_cycle=[spend(1, precursor), spend(1, amino), spend(1, donor), spend(1, fuel),
                   form(1, ready), form(1, spent), form(1, gdp), form(1, pi)],
        publish_extent=True,
    )
    # At dilute load assume equal activity per available RNA.
    modify_leu = cycle(
        rate=_shared * leu_precursor,
        per_cycle=[spend(1, leu_precursor), spend(1, amino), spend(1, donor), spend(1, fuel),
                   form(1, leu_ready), form(1, spent), form(1, gdp), form(1, pi)],
        publish_extent=True,
    )


leu_precursor = cell.stock(matrix, "mt_leu_uur_before_taurinomethylation", U)
active = cell.stock(matrix, "active_gtpbp3_mto1", U)
precursor = cell.stock(matrix, "trna_glu_before_taurinomethylation", U)
taurine = cell.stock(matrix, "taurine", U)
dhf = cell.stock(matrix, "dihydrofolate", U)
gdp = cell.stock(matrix, "gdp", U)
maturation = WobbleMaturation(enzyme=active, precursor=precursor, ready=unthiolated, amino=taurine,
                              leu_precursor=leu_precursor, leu_ready=leu,
                              donor=methylene, spent=dhf, fuel=gtp, gdp=gdp, pi=phosphate)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced delivery of assembled complexes.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative 20 T EARS2 lifetime.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (maturation, supply, loss,
    SharedDraw(pool=gdp).named("mitochondrial_matrix_gdp_shared_draw"))
# At fixed Glu precursor vary Leu precursor and watch TRMU access.
# GDP and DHF made here each count the combined taurine debit.
start: dict[Stock, Quantity] = {
    leu_precursor: 0 * U,
    active: 1 * U, precursor: 0 * U, taurine: 1 * U, dhf: 0 * U, gdp: 0 * U,
}
