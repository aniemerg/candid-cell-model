"""P04062 RHEA:13269, PMID 28126847 detergent-free liposome assays.
Assume the tracer on the lumenal leaflet is accessible to saposin C
and membrane-associated GBA1 at permissive acidity. Lipid composition
and saposin availability enter the effective turnover. No hydrolysis
on the cytosolic face after ATP10B flipping.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_galc import lipid
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_slc45a1 import lumen
from runs.contributions.l12_atp10b import glc_in
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalGBA1(Component):
    source = (
        "Assume a 1 U membrane half-response as for GALC. Set 0.3/T "
        "turnover to match basal ATP10B transfer at 1 U substrate, "
        "carrier and ATP without PC stimulation. Buffer water. "
        "Each hydrolyzed GlcCer yields one ceramide and one glucose."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ceramide: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.3 / T, nonnegative=True)
    digest = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                   per_cycle=[spend(1, substrate), form(1, ceramide), form(1, glucose)])


active = cell.stock(lysosome, "membrane_competent_gba1", U)
parts: tuple[Component, ...] = (
    LuminalGBA1(enzyme=active, substrate=glc_in, ceramide=lipid, glucose=lumen),
    Access(pool=glc_in).named("luminal_glccer_access"),
    # Loss here and alpha-synuclein capture in l12b_gba1_snca both draw on it.
    Access(pool=active).named("membrane_gba1_access"),
    synthesis(active, 0.05 * U / T, source="Match mature GALC arrival."),
    degradation(active, 0.05 / T, source="Borrow 20 T GALC lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
