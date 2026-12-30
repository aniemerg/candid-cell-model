"""Partition some productive Pol I into PTRF-assisted termination.

Q6NZI2 GO:0006363 IDA 487931. Mouse and yeast paused-complex release
assays (PMID 10589839) motivate an explicit terminal complex. Assume
one quarter of the pooled productive inventory is accessible at any time,
TTF-I implicit. Both routes return the same polymerase and one precursor
per completion. This optional nuclear cohort excludes caveolar protein.
Use 1/T encounter at unit available amounts and 0.5 T bound residence,
shorter than the 2 T mean lumped basal completion time. Neither fraction
nor timing was measured. Conserve the supplied release factor over 4 T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l07_sl1 as pol
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis
from runs.nuclear_inventory import cell, nucleus


class TerminalRelease(Component):
    source = "Q6NZI2. Only polymerase diverted from basal completion can enter assisted release."
    factor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    accessible = parameter(0.25, within=(0, 1))
    encounter = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(2 / T, nonnegative=True)
    # l09_polr1a owns the allocation across all productive Pol I exits.
    dock = cycle(
        rate=encounter * factor * accessible * productive,
        per_cycle=[spend(1, productive), spend(1, factor), form(1, bound)],
    )
    finish = cycle(
        rate=clearance * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, factor), form(1, precursor)],
        publish_extent=True,
    )


factor = cell.stock(nucleus, "available_ptrf", U)
bound = cell.stock(nucleus, "ptrf_terminal_pol_i", U)
extended = cell.stock(nucleus, "extended_47s_from_ptrf", U)
release = TerminalRelease(
    factor=factor, productive=pol.productive, bound=bound, free=pol.pol1_free, precursor=extended,
)
# Free nuclear PTRF is drawn by this channel and by the TTF1-paused
# complex in l06_ttf1, which holds one PTRF per docked complex, so its
# one policy is published here with the declaration.
parts: tuple[Component, ...] = (release, Access(pool=factor).named("nuclear_ptrf_access"))
# No added nuclear pulse by default. Endogenous partition is unknown.
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}


class NucleolarEndFormation(Component):
    source = (
        "PMID 25825154. Human DDX27 depletion enriches extended 47S "
        "independently of PeBoW. Resolve end formation on the PTRF cohort "
        "for bookkeeping, without inferring a specific PTRF interaction. "
        "Assume extended transcripts can mature through ATP-driven remodeling "
        "with nuclease buffered. Q96GQ7 RHEA:13065 supports ATPase chemistry, "
        "not the coupling ratio. Assume one ATP minimum per completed end "
        "and 1 T at unit partners as for A1 cleavage. Rapid nucleotide exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    extension: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    process = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, precursor),
                   form(1, extension), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


ddx27 = cell.stock(nucleus, "active_ddx27", U)
extension = cell.stock(nucleus, "excised_47s_extension", U)
parts += (
    NucleolarEndFormation(enzyme=ddx27, substrate=extended, precursor=pol.pre_rrna,
                          extension=extension, atp=energy.atp_c, adp=energy.adp_c,
                          phosphate=ions.phosphate_c),
    synthesis(ddx27, 0.1 * U / T, source="Assume balanced nucleolar delivery."),
    degradation(ddx27, 0.1 / T, source="Borrow 10 T DDX55 lifetime."),
)
start.update({ddx27: 1 * U, extended: 0 * U, extension: 0 * U})


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ddx27 = measured_lifetime("DDX27", ddx27)
parts = life_ddx27.renew(parts)
start.update(life_ddx27.start)


# Human DDX27 (UniProtKB Q96GQ7, GO:0005730 nucleolus, IDA, PMID 25825154) supplies
# NucleolarEndFormation.
# Human nucleolar DDX27 supports pre-rRNA end formation. Consider a competent RNA remodeling
# site. One ATP hydrolysis per processing event cannot be inferred from that role. PMID
# 25825154, UniProtKB Q96GQ7.
# Assume one competent remodeling site per chain and permissive accessory factors. The
# separate processing event retains its original ATP accounting. Combine entry and attainment
# of competence in one delivery route.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000124228, 26.9 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 765/400 T from the UniProt chain length. Select DDX27 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "DDX27", life_ddx27.arrival, location="nucleus", route="entry",
    resident=True, residues=765, ncpm=26.9, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
