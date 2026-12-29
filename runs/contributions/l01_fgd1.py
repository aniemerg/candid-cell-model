"""Cortactin-localized FGD1 uses the shared cortical CDC42 cohort.

P98174, PMID 8969170 supports CDC42 exchange. PMID 12913069
reports direct cortactin binding and targeting of Fgd1 to subcortical
actin. Transfer to human FGD1 with one enzyme per available cortactin
site. Supply already localized cortactin, distinct from the implicit
postsynaptic scaffold. Do not add another intrinsic hydrolysis step.

At fixed active FGD1 vary accessible cortactin and follow PAK3 and
Arp2/3 recruitment. Each exchange releases one GDP and loads one GTP
on the same CDC42. Include bound GEF in the cortactin and FGD1 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.contributions.l12_dnmbp import TubaRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CortactinRecruitment(TubaRecruitment):
    source = (
        "Borrow Tuba 1 T capture at unit inputs, 2 T residence and "
        "1/(U² T) local exchange. Assume only recruited FGD1 accesses "
        "this cohort. Allow two interactions per T as for Tuba."
    )


free = cell.stock(cytosol, "competent_fgd1", U)
scaffold = cell.stock(cytosol, "cortical_cortactin_sites", U)
bound = cell.stock(cytosol, "cortactin_fgd1", U)
parts: tuple[Component, ...] = (
    CortactinRecruitment(enzyme=free, scaffold=scaffold, recruited=bound, inactive=resting,
                         switched=active, donor=gtp, displaced=gdp),
    synthesis(free, 0 * U / T, source="Optional recruitable FGD1 pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime and protection upon capture."),
)
start: dict[Stock, Quantity] = {free: 0 * U, scaffold: 0 * U, bound: 0 * U}
