"""PIK3C2A and MTMR1 can cycle a surface PI3P pool.

PMID 8999962, recombinant human PI3KC2alpha acts on separately
presented PI and PI4P. Use a conditional PI branch of the surface
kinase recruited in l11_pik3c2a. Binding retains the entire docked
complex until escape or turnover, in competition with clathrin-pit
PI4P phosphorylation. Borrow the 0.12 U ATP midpoint and 1/T scale.
The bound intermediate retains PI. One ATP yields ADP and one PI3P.

Only the added MTMR1 population receives a new supply and loss.
PMIDs 11733541 and 27018598 support the phosphatase chemistry.
Recruitment to the same patch as the kinase is hypothetical. Return
the PI to the SCP2-accessible pool plus one free phosphate. One full
turn consumes ATP and produces ADP and phosphate without changing
net PI. No early endosomal, Golgi or initiation-patch PI3P is spent.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l10_nak import phosphate_c as phosphate
from runs.contributions.l11_pik3c2a import enzyme as kinase
from runs.contributions.l11_scp2 import surface as pi_lipid
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion12709(Component):
    source = (
        "RHEA:12709. O00443, PMID 8999962. Q13613, PMIDs 11733541 and 27018598. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    kinase: Stock = reads_amount(U)
    pi_lipid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pi3p: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_12709: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_atp = parameter(0.12 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * kinase * pi_lipid,
        per_cycle=[move(1, kinase, bound_12709), spend(1, pi_lipid)],
    )
    release = cycle(
        rate=off * bound_12709,
        per_cycle=[move(1, bound_12709, kinase), form(1, pi_lipid)],
    )
    convert = cycle(
        rate=turnover * bound_12709 * atp / (half_atp + atp),
        per_cycle=[
            move(1, bound_12709, kinase),
            spend(1, atp),
            form(1, pi3p),
            form(1, adp),
        ],
        publish_extent=True,
    )


class Conversion12316(Component):
    source = (
        "RHEA:12316. O00443, PMID 8999962. Q13613, PMIDs 11733541 and 27018598. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pi3p: Stock = reads_amount(U)
    pi_lipid: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    bound_12316: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * pi3p,
        per_cycle=[move(1, enzyme, bound_12316), spend(1, pi3p)],
    )
    release = cycle(
        rate=off * bound_12316,
        per_cycle=[move(1, bound_12316, enzyme), form(1, pi3p)],
    )
    convert = cycle(
        rate=turnover * bound_12316,
        per_cycle=[
            move(1, bound_12316, enzyme),
            form(1, pi_lipid),
            form(1, phosphate),
        ],
        publish_extent=True,
    )


pi3p = cell.stock(cytosol, "pm_pi3p", U)
enzyme = cell.stock(cytosol, "surface_active_mtmr1", U)
bound_12709 = cell.stock(cytosol, "mtmr1_surface_bound_pi_lipid_12709", U)
bound_12316 = cell.stock(cytosol, "mtmr1_surface_bound_pi3p_12316", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_mtmr1_surface_enzyme_access"),
    Conversion12709(
        kinase=kinase, pi_lipid=pi_lipid, atp=atp,
        pi3p=pi3p, adp=adp, bound_12709=bound_12709,
    ).named("met_mtmr1_surface_12709"),
    Access(pool=bound_12709, ceiling=4 / T).named("met_mtmr1_surface_12709_bound_access"),
    Conversion12316(
        enzyme=enzyme, pi3p=pi3p, pi_lipid=pi_lipid,
        phosphate=phosphate, bound_12316=bound_12316,
    ).named("met_mtmr1_surface_12316"),
    Access(pool=bound_12316, ceiling=4 / T).named("met_mtmr1_surface_12316_bound_access"),
)
start: dict[Stock, Quantity] = {
    pi3p: 0 * U,
    enzyme: 0 * U,
    bound_12709: 0 * U,
    bound_12316: 0 * U,
}
