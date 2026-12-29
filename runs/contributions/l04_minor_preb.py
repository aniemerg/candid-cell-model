"""Route a small cohort of other Pol II completions through minor pre-B.

R03 CPX-26506 Description estimates roughly one U12 intron in 300 introns.
Use 1/300 of the background locus weight in transcription.allocated as an
illustrative transcript share, an explicit one-intron proxy. Neither ACTB
nor ALDH2 is classified as a minor substrate. Human 3.3 Å pre-B cryo-EM
(PMID 38484052) resolves U11, U12 and the minor tri-snRNP together.
Represent U11/U12 as one recyclable recognition unit. Treat tri availability
as a throughput signal, leaving all U5 accounting to l04_minor_tri. This
does not reserve individual tri-particles during pre-B residence.

R-HSA-75080. The U11/U12 di-snRNP binds before the minor tri-particle.
Resolve ATP-dependent recognition without assigning an intrinsic ATPase
to either snRNA. Assume one effective ATP per successful assembly and
rapid adenylate exchange. Count A and pre-B in both U11 and U12 totals.
At matched precursor compare 0.01 and 0.1 U recognition capacity and
follow entry into pre-B. Split a 1 T recruitment delay equally at unit
ATP and 0.1 U of each particle type. Keep 1 T for later activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_minor_tri as minor, transcription as tx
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
    early: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    encounter = parameter(20 / (U * U * T), nonnegative=True)
    docking = parameter(20 / (U * T), nonnegative=True)
    progression = parameter(1 / T, nonnegative=True)
    recognize = cycle(
        rate=encounter * precursor * recognition * atp,
        per_cycle=[spend(1, precursor), spend(1, recognition), spend(1, atp),
                   form(1, early), form(1, adp), form(1, phosphate)], publish_extent=True,
    )
    recruit = flow(source=early, target=assembled, rate=docking * early * tri, publish_total=True)
    activate = cycle(
        rate=progression * assembled,
        per_cycle=[spend(1, assembled), form(1, recognition), form(1, activated)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "minor_precursor", U)
recognition = cell.stock(nucleus, "minor_u11_u12_capacity", U)
early = cell.stock(nucleus, "minor_a_complex", U)
pre_b = cell.stock(nucleus, "minor_pre_b_rna", U)
activated = cell.stock(nucleus, "minor_activated_rna", U)
supply = BackgroundRNA(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available, precursor=precursor,
)
assembly = MinorRecruitment(
    early=early, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
    precursor=precursor, recognition=recognition, tri=minor.tri, assembled=pre_b, activated=activated,
)
parts: tuple[Component, ...] = (supply, assembly)
start: dict[Stock, Quantity] = {precursor: 0 * U, recognition: 0.1 * U, early: 0 * U, pre_b: 0 * U, activated: 0 * U}
