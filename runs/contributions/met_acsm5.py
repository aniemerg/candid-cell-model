"""Matrix ACSM5 can supply octanoyl-CoA to the ETF pathway.

The annotated reaction specifies a medium-chain fatty acid class.
Select octanoate as a conditional C8 substrate as in l10_acsm4.
No chain-specific human activity or preference is inferred.
Binding withdraws octanoate from ACSM4. Lump adenylation and
thioester formation into one ATP and CoA dependent completion,
returning AMP and diphosphate to matrix tRNA charging products.
The C8 thioester joins the substrate pool of ACADM.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 10 T mean residence. The 4/T access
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
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l10_acsm4 import octanoate as acid
from runs.contributions.l10_etf import octanoyl as ester
from runs.contributions.l10_exchange import atp_m as atp
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion48340(Component):
    source = (
        "RHEA:48340. Q6NUN0, GO:0015645 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    bound_48340: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * acid,
        per_cycle=[move(1, enzyme, bound_48340), spend(1, acid)],
    )
    release = cycle(
        rate=off * bound_48340,
        per_cycle=[move(1, bound_48340, enzyme), form(1, acid)],
    )
    convert = cycle(
        rate=turnover * bound_48340 * atp / (half + atp) * coa / (half + coa),
        per_cycle=[
            move(1, bound_48340, enzyme),
            spend(1, atp),
            spend(1, coa),
            form(1, ester),
            form(1, amp),
            form(1, ppi),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_acsm5", U)
bound_48340 = cell.stock(matrix, "acsm5_bound_acid_48340", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_acsm5_enzyme_access"),
    Conversion48340(
        enzyme=enzyme, acid=acid, atp=atp,
        coa=coa, ester=ester, amp=amp, ppi=ppi, bound_48340=bound_48340,
    ).named("met_acsm5_48340"),
    Access(pool=bound_48340, ceiling=4 / T).named("met_acsm5_48340_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_48340: 0 * U,
}
