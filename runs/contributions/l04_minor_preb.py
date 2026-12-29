"""Route a small cohort of other Pol II completions through minor pre-B.

R03 CPX-26506 Description estimates roughly one U12 intron in 300 introns.
Use 1/300 of the background locus weight in transcription.allocated as an
illustrative transcript share, an explicit one-intron proxy. Neither ACTB
nor ALDH2 is classified as a minor substrate. Human 3.3 Å pre-B cryo-EM
(PMID 38484052) resolves U11, U12 and the minor tri-snRNP together.
Represent U11/U12 as one recyclable recognition unit. R-HSA-75081
and PMID 10207048 motivate a distinct B state after recruitment of
U4atac/U6atac.U5. Count the minor pair and shared U5 in both pre-B
and B. Approximate later particle recovery at activation, returning
a reannealed minor pair and free U5. Hold the recognition unit through
B as an accounting proxy for later recycling. Compare 0.01 and 0.05 U
initial pair and follow U5 availability to the major route.

R-HSA-75080. The U11/U12 di-snRNP binds before the minor tri-particle.
Resolve ATP-dependent recognition without assigning an intrinsic ATPase
to either snRNA. Assume one effective ATP per successful assembly and
rapid adenylate exchange. Count A and pre-B in both U11 and U12 totals.
At matched precursor compare 0.01 and 0.1 U recognition capacity and
follow entry into pre-B. Split a 1 T recruitment delay equally at unit
ATP and 0.1 U of each particle type. Split 1 T equally between pre-B and B.

Q15696. PMID 21041408 and doi:10.1038/ncomms7042 support ZRSR2
in early U12-type recognition. Assume one factor per committed RNA
through B, with release at activation as for the U11/U12 allotment.
Normalize capture at 0.1 U factor to preserve the reference delay.
Compare 0.01 and 0.1 U available ZRSR2 for tri-particle demand and
minor ligation. Count A, pre-B and B toward total ZRSR2. No effect
on major substrates inferred here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_minor_tri as minor, transcription as tx
from runs.contributions.l04_u46 import u5
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class BackgroundRNA(Component):
    source = "CPX-26506. Use a fixed fraction of the 1 U background weight."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=precursor,
        rate=ac.elongation.turnover * productive * (1 * U / 300) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


class MinorRecruitment(Component):
    source = "CPX-26506. One recognition unit committed per precursor until activation."
    precursor: Stock = reads_amount(U)
    recognition: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    encounter = parameter(20 / (U * U * T), nonnegative=True)
    docking = parameter(20 / (U * T), nonnegative=True)
    progression = parameter(2 / T, nonnegative=True)
    # PMID 33509932. SCNM1 plays an SF3a-like structural role in
    # activated human minor spliceosomes. Count one SCNM1 at entry
    # with SF3B1 already in U12 (l04_sf3b6). No second SF3b draw.
    # Split 0.5 T among capture at 0.1 U and activation. Assume
    # factor recovery with recognition capacity. Include stabilized
    # in RNA, U5, minor pair, ZRSR2, U11/U12 and SCNM1 totals.
    # Vary SCNM1 to compare U5 return at matched minor B input.
    scnm1: Stock = reads_amount(U)
    stabilized: Stock = reads_amount(U)
    stabilization = parameter(40 / (U * T), nonnegative=True)
    activation = parameter(4 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(tri, capacity=ceiling * tri, grant=proportional)
    recognize = cycle(
        rate=encounter * precursor * recognition * atp * factor / (0.1 * U),
        per_cycle=[spend(1, precursor), spend(1, factor), spend(1, recognition), spend(1, atp),
                   form(1, early), form(1, adp), form(1, phosphate)], publish_extent=True,
    )
    # PMID 38484052, human pre-B, PDB 8Y6O. Resolve one DIM2
    # and one CENATAC per recruited minor tri-particle. This is
    # nuclear CENATAC outside the mitotic l05_cenatac pool. Lump
    # docking and protein binding together and assume both return
    # on pre-B exit. Normalize at recognition-scale 0.1 U each.
    # Count pre-B in both totals. At matched U5 vary TXNL4B for
    # A backlog, uncommitted tri-particle recycling and B entry.
    dim2: Stock = reads_amount(U)
    cenatac: Stock = reads_amount(U)
    recruit = cycle(rate=docking * early * tri * dim2 * cenatac / (0.01 * U * U),
                    per_cycle=[spend(1, early), spend(1, tri), spend(1, dim2), spend(1, cenatac), form(1, assembled)], publish_extent=True)
    form_b = cycle(rate=progression * assembled,
                   per_cycle=[spend(1, assembled), form(1, b), form(1, dim2), form(1, cenatac)],
                   publish_extent=True)
    stabilize = cycle(rate=stabilization * b * scnm1,
                      per_cycle=[spend(1, b), spend(1, scnm1), form(1, stabilized)])
    activate = cycle(
        rate=activation * stabilized,
        per_cycle=[spend(1, stabilized), form(1, scnm1), form(1, factor), form(1, recognition), form(1, activated), form(1, pair), form(1, u5)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "minor_precursor", U)
recognition = cell.stock(nucleus, "minor_u11_u12_capacity", U)
zrsr2 = cell.stock(nucleus, "available_zrsr2", U)
early = cell.stock(nucleus, "minor_a_complex", U)
pre_b = cell.stock(nucleus, "minor_pre_b_rna", U)
b = cell.stock(nucleus, "minor_b_complex", U)
activated = cell.stock(nucleus, "minor_activated_rna", U)
supply = BackgroundRNA(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available, precursor=precursor,
)
scnm1 = cell.stock(nucleus, "available_scnm1", U)
stabilized = cell.stock(nucleus, "minor_scnm1_sf3b", U)
dim2 = cell.stock(nucleus, "free_txnl4b", U)
cenatac = cell.stock(nucleus, "minor_cenatac", U)
assembly = MinorRecruitment(dim2=dim2, cenatac=cenatac,
    scnm1=scnm1, stabilized=stabilized,
    factor=zrsr2, early=early, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
    pair=minor.pair, u5=u5, b=b,
    precursor=precursor, recognition=recognition, tri=minor.tri, assembled=pre_b, activated=activated,
)
parts: tuple[Component, ...] = (supply, assembly)
start: dict[Stock, Quantity] = {scnm1: 0.1 * U, stabilized: 0 * U, zrsr2: 0.1 * U, precursor: 0 * U, recognition: 0.1 * U, early: 0 * U, pre_b: 0 * U, b: 0 * U, activated: 0 * U}


start.update({dim2: 0.1 * U, cenatac: 0.1 * U})
