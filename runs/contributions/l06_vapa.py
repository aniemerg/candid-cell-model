"""At fixed AGO2 and miR-106, compare available silencing complexes
with and without VAPA messages. Shared AGO2 is also required for let-7
loading. Count retained guide and scaffold once per occupied transcript.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ago2 import ago2, loaded as loaded26
from runs.contributions.l06_mir132 import effector as scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VapaOccupancy(Component):
    source = (
        "Reactome 99 R-HSA-8948641, PMID 22000013. Select AGO2 and "
        "TNRC6C as representatives for a single effective guide site. "
        "Assume mature miR-106 family guide and scaffold recruitment "
        "before target binding, rapid passenger disposal, 1 T unit-input "
        "binding and 1 T dissociation. Closed pulse without transcript "
        "decay. Binding alone assigns no protein effect or PTEN rescue."
    )
    guide: Stock = reads_amount(U)
    ago: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * ago * guide, per_cycle=[move(1, ago, loaded), spend(1, guide)])
    recruit = cycle(rate=binding * loaded * scaffold,
                    per_cycle=[move(1, loaded, ready), spend(1, scaffold)])
    detach = cycle(rate=release * ready, per_cycle=[move(1, ready, loaded), form(1, scaffold)])
    bind = cycle(rate=binding * ready * message,
                 per_cycle=[move(1, ready, bound), spend(1, message)], publish_extent=True)
    free = cycle(rate=release * bound, per_cycle=[move(1, bound, ready), form(1, message)])


message = cell.stock(cytosol, "vapa_mrna", U)
start: dict[Stock, Quantity] = {message: 0 * U}
parts: tuple[Component, ...] = (
    Access(pool=message).named("vapa_message_access"),
)


# Reactome 99 R-HSA-8948641 (106), R-HSA-8948582 (17),
# R-HSA-8948594 (19a), R-HSA-8948621 (20), PMID 22000013.
# Vary miR-20 at fixed miR-17 and compare AGO2 loading and message
# partition. Aggregate paralogs within each family. Assume equal
# kinetics and count only the first occupied site on a transcript,
# without inferring that other sites physically overlap.
def guide_cohort(name: str, guide_name: str, target=message, label="vapa", mechanism=VapaOccupancy):
    guide, loaded, ready, bound = (
        cell.stock(cytosol, key, U) for key in (
            guide_name, f"ago2_{name}", f"ago2_{name}_tnrc6c", f"{label}_ago2_{name}_tnrc6c",
        )
    )
    start.update({s: 0 * U for s in (guide, loaded, ready, bound)})
    route = mechanism(guide=guide, ago=ago2, scaffold=scaffold, loaded=loaded,
                          ready=ready, message=target, bound=bound).named(label + "_" + name)
    return guide, loaded, ready, bound, route


guide, loaded, ready, bound, route = guide_cohort("mir106", "mir106_family_guide")
guide17, loaded17, ready17, bound17, route17 = guide_cohort("mir17", "mir17_guide")
guide19, loaded19, ready19, bound19, route19 = guide_cohort("mir19a", "mir19a_guide")
guide20, loaded20, ready20, bound20, route20 = guide_cohort("mir20", "mir20_family_guide")
parts += (route, route17, route19, route20)


class PseudogeneOccupancy(VapaOccupancy):
    source = (
        "Reactome 99 R-HSA-8948524, PMID 20577206. Sense PTENP1 RNA "
        "binds miR-19b RISC. Preserve its distinct identity from miR-19a. "
        "Use the same single-site, 1 T unit-input assumptions as for VAPA. "
        "At fixed free guide supply compare remaining AGO2 and TNRC6C "
        "for MYC and VAPA binding. No pseudogene translation inferred."
    )


pseudogene = cell.stock(cytosol, "ptenp1_sense_rna", U)
start[pseudogene] = 0 * U
guide19b, loaded19b, ready19b, bound19b, route19b = guide_cohort(
    "mir19b", "mir19b_guide", pseudogene, "ptenp1", PseudogeneOccupancy,
)
parts += (route19b,)


class PseudogeneCapture(Component):
    source = (
        "Reactome 99 R-HSA-8948536, PMID 20577206. Use the existing "
        "miR-20:AGO2:TNRC6C pool. Assume equal 1 T residence and unit "
        "capture on VAPA and PTENP1. Compare VAPA occupancy at fixed "
        "miR-20 and variable PTENP1. Count both targets in guide totals "
        "and both miR-19b and miR-20 complexes in the PTENP1 total."
    )
    loaded: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    occupy = cycle(rate=binding * loaded * target,
                   per_cycle=[move(1, loaded, held), spend(1, target)], publish_extent=True)
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, loaded), form(1, target)])


held20 = cell.stock(cytosol, "ptenp1_ago2_mir20_tnrc6c", U)
start[held20] = 0 * U
parts += (
    PseudogeneCapture(loaded=ready20, target=pseudogene, held=held20),
    Access(pool=pseudogene).named("ptenp1_access"),
    Access(pool=ready20).named("mir20_risc_access"),
)


class PtenOccupancy(VapaOccupancy):
    source = (
        "Reactome 99 R-HSA-8944706, PMID 20223231 and PMID 17681183. "
        "Select noncleaving AGO2:miR-21 with TNRC6C. Borrow 1 T "
        "unit-input capture and release from VAPA. At fixed guides "
        "compare TNRC6C availability for miR-20 capture of PTENP1. "
        "An occupied PTEN transcript remains intact over this interval."
    )


pten_message = cell.stock(cytosol, "pten_mrna", U)
start[pten_message] = 0 * U
guide21, loaded21, ready21, bound21, route21 = guide_cohort(
    "mir21", "mir21_guide", pten_message, "pten", PtenOccupancy,
)
parts += (route21,)


class PtenCapture(PseudogeneCapture):
    source = (
        "Reactome 99 R-HSA-8944632, PMID 20388916 and 22000013. "
        "Reuse loaded miR-106 without a second AGO2 charge. At fixed "
        "PTEN vary VAPA and follow miR-106 versus miR-21 occupancy. "
        "Borrow equal unit-input capture and 1 T residence. Treat only "
        "the first complex per message and omit any inferred slicing."
    )


# R-HSA-8944483, PMIDs 18327259 and 20388916. As for miR-106,
# assume miR-17 competes for first occupancy, with one AGO2 and one
# TNRC6C in either held state and no relative affinity inferred.
def pten_capture(name: str, risc: Stock):
    held = cell.stock(cytosol, f"pten_ago2_{name}_tnrc6c", U)
    start[held] = 0 * U
    capture = PtenCapture(loaded=risc, target=pten_message, held=held).named("pten_" + name)
    return held, capture


pten106, capture106 = pten_capture("mir106", ready)
pten17, capture17 = pten_capture("mir17", ready17)
parts += (
    capture106, capture17, Access(pool=pten_message).named("pten_message_access"),
    Access(pool=ready).named("mir106_risc_access"),
    Access(pool=ready17).named("mir17_risc_access"),
)

# R-HSA-8944522, PMIDs 18327259 and 20388916. Keep miR-19a
# independent from miR-19b. A PTEN-bound unit cannot occupy VAPA
# until release. Compare free miR-19a RISC across PTEN inputs.
pten19, capture19 = pten_capture("mir19a", ready19)
parts += (capture19, Access(pool=ready19).named("mir19a_risc_access"))

# R-HSA-8948569, PMID 20577206. At fixed miR-19b vary sense PTENP1.
# Each complex holds one distinguishable transcript but uses the same
# finite guide supply. Count both complexes in AGO2 totals.
pten19b, capture19b = pten_capture("mir19b", ready19b)
parts += (capture19b, Access(pool=ready19b).named("mir19b_risc_access"))

# R-HSA-8945709, PMIDs 20577206 and 22000013. One guide must now
# be counted across three different transcripts. Reuse the miR-20
# access limit above, including dissociation of free RISC.
pten20, capture20 = pten_capture("mir20", ready20)
parts += (capture20,)

# Reactome 99. These additional guides have only the PTEN target in
# this module. Compare guide-20 allocation across its three substrates
# as PTEN becomes occupied by another guide. Assume equal unit-input
# encounter and 1 T residence as for miR-21. No expression hierarchy.
pten_cohorts = {
    name: guide_cohort(name, name + "_guide", pten_message, "pten", PtenOccupancy)
    for name in (
        "mir205",  # R-HSA-8944684, PMIDs 22374676 and 23856247
        "mir214",  # R-HSA-8944650, PMID 18199536
        "mir22",   # R-HSA-8944538, PMID 20388916
        "mir25",   # R-HSA-8944569, PMID 20388916
        "mir93",   # R-HSA-8944599, PMID 20388916. Distinct from l05_mir93_locus (miR-9-3).
    )
}
parts += tuple(cohort[-1] for cohort in pten_cohorts.values())
guide205, loaded205, ready205, bound205, route205 = pten_cohorts["mir205"]
guide214, loaded214, ready214, bound214, route214 = pten_cohorts["mir214"]
guide22, loaded22, ready22, bound22, route22 = pten_cohorts["mir22"]


class FamilyCapture(Component):
    source = (
        "Reactome 99 R-HSA-2318752, PMIDs 19487573 and 20080666. "
        "For this comparison supply only miR-26a in the existing "
        "miR-26 family cohort. Hold loaded AGO2 and TNRC6C together "
        "on PTEN, reducing CDC6 access until release. No new loading "
        "or guide loss here. Borrow 1 T unit-input encounter and "
        "residence from miR-132, pooling effector and target capture."
    )
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * loaded * effector * template,
                 per_cycle=[move(1, template, bound), spend(1, loaded), spend(1, effector)],
                 publish_extent=True)
    detach = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, template), form(1, loaded), form(1, effector)])


pten26 = cell.stock(cytosol, "pten_ago2_mir26a_tnrc6c", U)
start[pten26] = 0 * U
parts += (
    FamilyCapture(loaded=loaded26, effector=scaffold, template=pten_message, bound=pten26),
    Access(pool=loaded26).named("mir26_loaded_access"),
)
