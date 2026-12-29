"""A finite respiratory pulse feeding matrix ADP phosphorylation.

Matrix indexes the matrix-associated inner membrane system here. Q is in
the membrane and cytochrome c faces the intermembrane space. Neither is a
soluble matrix metabolite. Gradient units count available proton equivalents,
not pH, voltage or free energy. Buffered matrix protons and water are implicit.
Treat initial active complexes as stable, allowing additional monomers from
MT-ATP6/8 assembly. Count complete catalytic complexes in U. Two already
assembled monomers supply a dimer, without new c-ring or stalk demand.
All starts are synthetic. No pre-existing gradient or reduced cytochrome c in
this cohort. Forward-only encounter laws approximate the initially driven
regime without feedback, reverse flux, leak or transport costs. Coefficients
chosen for turnover on the order of one T at the initial pool scale.

R-HSA-9866171 cytochrome c reductase (Reactome release 99): MT-CYB,
CYC1, UQCRFS1, UQCRC1, UQCRC2, UQCRB, UQCRQ, UQCRH, UQCR10 and UQCR11
with hemes and the 2Fe-2S cluster. The assembled complex is the
stock used below. It had no loss, so every assembly pulse in
l03_uqcc6 raised it for good. It now retires at a measured rate with
a balancing supply. Free subunits stay in the l03 assembly files, and
complexes held in the COX7A2L supercomplex of l03_cox7a2l are spared.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ComplexIII(Component):
    source = (
        "R03 CPX-560 Description and GO:0008121 (ECO:0000353 physical evidence). "
        "Borrow net 4 H+ equivalents per QH2 and two one-electron cyt c acceptors "
        "from Beard 2005 cardiac mitochondrial model, complex III balance, "
        "doi:10.1371/journal.pcbi.0010036. Lump sequential acceptor encounters "
        "as first order in available oxidized cyt c. No inferred binding ratio."
    )
    active: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    pump = cycle(
        rate=activity * active * qh2 * oxidized,
        per_cycle=[spend(1, qh2), spend(2, oxidized), form(1, q),
                   form(2, reduced), form(4, drive)],
        publish_extent=True,
    )


class CristaAssembly(Component):
    source = (
        "R-HSA-8949580 and PMID 25285856. Inner-membrane dimers line "
        "crista ridges. Approximate a minimal row segment by two dimers. "
        "Assume association 0.25/(U T) and dissociation 0.1/T at both "
        "steps, to resolve redistribution on the respiratory timescale. "
        "No geometric or catalytic advantage is inferred."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    row: Stock = reads_amount(U)
    pair_rate = parameter(0.25 / (U * T), nonnegative=True)
    align_rate = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    pair = cycle(rate=pair_rate * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True)
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, monomer)])
    align = cycle(rate=align_rate * dimer * dimer,
                  per_cycle=[spend(2, dimer), form(1, row)], publish_extent=True)
    separate = cycle(rate=off * row, per_cycle=[spend(1, row), form(2, dimer)])


class ATPSynthase(Component):
    source = (
        "Watt et al. 2010 PMID 20847295, bovine mitochondrial rotor structure. "
        "Borrow inferred 8 H+ per rotation yielding 3 ATP for this human example. "
        "Count rotations, using linear dependence on each substrate and drive "
        "as a low-availability approximation. Assume identical per-rotor "
        "activity in isolated monomers, dimers and paired dimers."
    )
    active: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    row: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(0.01 / (U * U * U * T), nonnegative=True)
    rotate = cycle(
        rate=activity * (active + 2 * dimer + 4 * row) * drive * adp * phosphate,
        per_cycle=[spend(8, drive), spend(3, adp), spend(3, phosphate), form(3, atp)],
        publish_extent=True,
    )


ubiquinol = cell.stock(matrix, "ubiquinol", U)
ubiquinone = cell.stock(matrix, "ubiquinone", U)
oxidized_c = cell.stock(matrix, "oxidized_cytochrome_c", U)
reduced_c = cell.stock(matrix, "reduced_cytochrome_c", U)
gradient = cell.stock(matrix, "proton_gradient_equivalents", U)
phosphate = cell.stock(matrix, "phosphate", U)
active_iii = cell.stock(matrix, "active_complex_iii", U)
active_v = cell.stock(matrix, "active_atp_synthase", U)
dimer = cell.stock(matrix, "atp_synthase_dimer", U)
row = cell.stock(matrix, "atp_synthase_dimer_pair", U)

complex_iii = ComplexIII(active=active_iii, qh2=ubiquinol, q=ubiquinone,
                         oxidized=oxidized_c, reduced=reduced_c, drive=gradient)

assembly = CristaAssembly(monomer=active_v, dimer=dimer, row=row)
synthase = ATPSynthase(active=active_v, dimer=dimer, row=row, drive=gradient, phosphate=phosphate,
                        adp=adp_m, atp=atp_m)
# Mathieson PMID 29449567 Data 2, non-dividing primary human hepatocytes,
# gene level: UQCR10 180.023 and 180.576 h (row 5249), UQCRC2 214.456
# and 205.073 (row 5252), UQCRC1 224.995 and 218.812 (row 5251), UQCRFS1
# 288.077 and 200.609 (row 5253). Take the shortest, UQCR10, as the bound
# on a whole particle, at the 10 min/T clock of l03_slc25a13. Niu PMID
# 35579278 EV2 Tab3 copies per hepatocyte span MT-CYB 2.72e5 (row 2942)
# to UQCRC2 9.14e6 (row 3813), so cytochrome b is the scarcest listed
# chain by more than threefold. Not mapped to U.
iii_loss = 0.693147 / (180.2995 * 6 * T)
parts: tuple[Component, ...] = (
    complex_iii, synthase, assembly, Access(pool=dimer).named("atp_synthase_dimer_access"),
    # Supply balances 1 U and absorbs the basal assembly route. Pulses
    # through l03_uqcc6 add to it. Loss and the supercomplex both draw.
    synthesis(active_iii, iii_loss * (1 * U), source="Balance unit assembled complex III."),
    degradation(active_iii, iii_loss, source="Hepatocyte UQCR10 half-life proxy above."),
    Access(pool=active_iii).named("active_complex_iii_access"),
    # Crista pairing above and the DNAJC30 beta-site wear step in
    # l03b_dnajc30_atp5f1b both draw on the monomer pool, so the owner
    # carries one allocation policy for it.
    Access(pool=active_v).named("active_atp_synthase_access"),
)
start: dict[Stock, Quantity] = {
    dimer: 0 * U, row: 0 * U,
    ubiquinol: 2 * U, ubiquinone: 1 * U, oxidized_c: 4 * U, reduced_c: 0 * U,
    gradient: 0 * U, phosphate: 3 * U, active_iii: 1 * U, active_v: 1 * U,
}
