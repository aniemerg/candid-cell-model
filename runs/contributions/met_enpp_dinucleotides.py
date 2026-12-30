"""Surface ENPP3 and ENPP4 compete for diadenosine triphosphate.

GO:0047710 supports cleavage to AMP and ADP by either hydrolase.
GO:0004081 supports asymmetric cleavage of a dinucleoside
tetraphosphate by ENPP3. Use Ap4A as an illustrative substrate for
this class. R-HSA-6800426 gives membrane context for ENPP4. Assume
available external sites and permissive metal ions. Both ENPP3
substrates compete for its free sites. Keep the two enzymes separate.
One occupied site carries both adenosyl groups and all three or four
phosphates. The triphosphate route supplies ADP directly to ENTPD2.
The tetraphosphate route supplies extracellular ATP. Both supply AMP
to NT5E. Do not substitute cytosolic dinucleotides or assume release.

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
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l10_nt5e import amp
from runs.contributions.l11_entpd2 import adp
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion1(Component):
    source = (
        "O14638 RHEA:13893. ENPP3, PMID 12846830 and ENPP4, PMID 22995898 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enpp3: Stock = reads_amount(U)
    ap3a: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_1: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enpp3 * ap3a,
        per_cycle=[move(1, enpp3, bound_1), spend(1, ap3a)],
    )
    release = cycle(
        rate=off * bound_1,
        per_cycle=[move(1, bound_1, enpp3), form(1, ap3a)],
    )
    convert = cycle(
        rate=turnover * bound_1,
        per_cycle=[
            move(1, bound_1, enpp3),
            form(1, amp),
            form(1, adp),
        ],
        publish_extent=True,
    )


class Conversion2(Component):
    source = (
        "Q9Y6X5 RHEA:13893. ENPP3, PMID 12846830 and ENPP4, PMID 22995898 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enpp4: Stock = reads_amount(U)
    ap3a: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_2: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enpp4 * ap3a,
        per_cycle=[move(1, enpp4, bound_2), spend(1, ap3a)],
    )
    release = cycle(
        rate=off * bound_2,
        per_cycle=[move(1, bound_2, enpp4), form(1, ap3a)],
    )
    convert = cycle(
        rate=turnover * bound_2,
        per_cycle=[
            move(1, bound_2, enpp4),
            form(1, amp),
            form(1, adp),
        ],
        publish_extent=True,
    )


class Conversion3(Component):
    source = (
        "O14638 RHEA:22484. ENPP3, PMID 12846830 and ENPP4, PMID 22995898 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enpp3: Stock = reads_amount(U)
    ap4a: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bound_3: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enpp3 * ap4a,
        per_cycle=[move(1, enpp3, bound_3), spend(1, ap4a)],
    )
    release = cycle(
        rate=off * bound_3,
        per_cycle=[move(1, bound_3, enpp3), form(1, ap4a)],
    )
    convert = cycle(
        rate=turnover * bound_3,
        per_cycle=[
            move(1, bound_3, enpp3),
            form(1, amp),
            form(1, atp),
        ],
        publish_extent=True,
    )


ap3a = cell.stock(cytosol, "outside_diadenosine_triphosphate", U)
ap4a = cell.stock(cytosol, "outside_diadenosine_tetraphosphate", U)
enpp3 = cell.stock(cytosol, "surface_enpp3", U)
enpp4 = cell.stock(cytosol, "surface_enpp4", U)
bound_1 = cell.stock(cytosol, "outside_enpp_dinucleotides_bound_ap3a_1", U)
bound_2 = cell.stock(cytosol, "outside_enpp_dinucleotides_bound_ap3a_2", U)
bound_3 = cell.stock(cytosol, "outside_enpp_dinucleotides_bound_ap4a_3", U)
parts: tuple[Component, ...] = (
    synthesis(enpp3, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enpp3, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enpp3, ceiling=4 / T).named("met_enpp_dinucleotides_enpp3_access"),
    synthesis(enpp4, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enpp4, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enpp4, ceiling=4 / T).named("met_enpp_dinucleotides_enpp4_access"),
    Conversion1(
        enpp3=enpp3, ap3a=ap3a, amp=amp,
        adp=adp, bound_1=bound_1,
    ).named("met_enpp_dinucleotides_1"),
    Access(pool=bound_1, ceiling=4 / T).named("met_enpp_dinucleotides_1_bound_access"),
    Conversion2(
        enpp4=enpp4, ap3a=ap3a, amp=amp,
        adp=adp, bound_2=bound_2,
    ).named("met_enpp_dinucleotides_2"),
    Access(pool=bound_2, ceiling=4 / T).named("met_enpp_dinucleotides_2_bound_access"),
    Conversion3(
        enpp3=enpp3, ap4a=ap4a, amp=amp,
        atp=atp, bound_3=bound_3,
    ).named("met_enpp_dinucleotides_3"),
    Access(pool=bound_3, ceiling=4 / T).named("met_enpp_dinucleotides_3_bound_access"),
    Access(pool=ap3a).named("met_enpp_dinucleotides_ap3a_access"),
)
start: dict[Stock, Quantity] = {
    ap3a: 0 * U,
    ap4a: 0 * U,
    enpp3: 0 * U,
    enpp4: 0 * U,
    bound_1: 0 * U,
    bound_2: 0 * U,
    bound_3: 0 * U,
}
