"""Peroxisomal EHHADH can supply 3-oxodecanoyl-CoA from a 3S hydroxyester.

GO:0003857 supports the NAD-dependent 3S dehydrogenase activity.
Use a compatible C10 chain in an initial oxidative interval. Keep the
3S substrate separate from the 3R intermediate of HSD17B4. This
branch does not use the latter or interconvert the stereoisomers.
No 3S hydration flux or initial substrate source is inferred here.
Both oxidations require the same peroxisomal NAD+. Both feed the
C10 ketone already available to ACAA1 in l06_px_c12_to_c8. Free
CoA enters and acetyl-CoA leaves only upon that later thiolysis.
No direct oxygen requirement is assigned to this dehydrogenation.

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
from runs.contributions.l01_hsd17b4 import nad
from runs.contributions.l01_hsd17b4 import nadh
from runs.contributions.l06_px_c12_to_c8 import c10_steps as turn
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Conversion3857(Component):
    source = (
        "GO:0003857. Q08426, PMID 15060085, IDA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_3857: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * hydroxy,
        per_cycle=[move(1, enzyme, bound_3857), spend(1, hydroxy)],
    )
    release = cycle(
        rate=off * bound_3857,
        per_cycle=[move(1, bound_3857, enzyme), form(1, hydroxy)],
    )
    convert = cycle(
        rate=turnover * bound_3857 * nad / (half + nad),
        per_cycle=[
            move(1, bound_3857, enzyme),
            spend(1, nad),
            form(1, keto),
            form(1, nadh),
        ],
        publish_extent=True,
    )


keto = turn[2]
hydroxy = cell.stock(peroxisome, "3s_hydroxy_c10_coa", U)
enzyme = cell.stock(peroxisome, "peroxisomal_active_ehhadh", U)
bound_3857 = cell.stock(peroxisome, "ehhadh_hydroxy_bound_hydroxy_3857", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_ehhadh_hydroxy_enzyme_access"),
    Conversion3857(
        enzyme=enzyme, hydroxy=hydroxy, nad=nad,
        keto=keto, nadh=nadh, bound_3857=bound_3857,
    ).named("met_ehhadh_hydroxy_3857"),
    Access(pool=bound_3857, ceiling=4 / T).named("met_ehhadh_hydroxy_3857_bound_access"),
)
start: dict[Stock, Quantity] = {
    hydroxy: 0 * U,
    enzyme: 0 * U,
    bound_3857: 0 * U,
}
