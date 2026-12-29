"""K36-recruited DNMT3A shares CpG dyads with DNMT3B.

Q9Y6K1 RHEA:13681. Mouse stromal profiling and PWWP assays (PMID
31485078) support H3K36me2 recruitment. PMID 19834512 demonstrates
ADD recognition of H3K4me0. Assume the unmodified K4 fraction estimates
local access independently of K36. Count all recruited DNMT3A units
including SUMO1- and HDAC1-associated forms with the same competence.
No methyltransferase effect assigned to those associations.

Compare equal numbers of empty dyads and H3K36me2 sites with different
free DNMT3A supply. One initial methyl group per dyad feeds the shared
DNMT1 maintenance pool as in l12_dnmt3b. A dyad completed through this
route costs two SAM across the two reactions. Include MeCP2 occupancy
in completed dyads. Do not infer a specific sequence or locus.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_cbx4_sumo import docked, held
from runs.contributions.l07_dnmt1 import hemi
from runs.contributions.l07_kdm4a import a, bound_a
from runs.contributions.l07_kmt2a import me0, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dnmt3b import empty


class RecruitedDnmt3a(Component):
    source = (
        "PMID 31485078 and 19834512. Borrow DNMT3B scale per recruited "
        "unit at full K4 accessibility. Ignore rapid ADD residence and "
        "absorb strand selection and assembly into effective activity."
    )
    active: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=activity * (active + sumo + associated) * (permissive / (4 * U)) * dyad * donor,
        per_cycle=[move(1, dyad, single), move(1, donor, spent)], publish_extent=True,
    )


writer = RecruitedDnmt3a(
    active=bound_a, sumo=docked, associated=held, permissive=me0, dyad=empty, single=hemi,
    donor=sam, spent=sah,
)
parts: tuple[Component, ...] = (
    writer, RemodelerAccess(pool=empty).named("unmodified_cpg_access"),
    pt.synthesis(a, 0.05 * U / T, source="Assume balanced supply at 1 U free DNMT3A."),
    pt.degradation(a, 0.05 / T, source="Borrow 20 T DNMT3B free lifetime."),
)
start: dict[Stock, Quantity] = {}
