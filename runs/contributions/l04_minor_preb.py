"""Route a small cohort of other Pol II completions through minor pre-B.

R03 CPX-26506 Description estimates roughly one U12 intron in 300 introns.
Use 1/300 of the background locus weight in transcription.allocated as an
illustrative transcript share, an explicit one-intron proxy. Neither ACTB
nor ALDH2 is classified as a minor substrate. Human 3.3 Å pre-B cryo-EM
(PMID 38484052) resolves U11, U12 and the minor tri-snRNP together.
Represent U11/U12 as one recyclable recognition unit. Treat tri availability
as a throughput signal, leaving all U5 accounting to l04_minor_tri. This
does not reserve individual tri-particles during pre-B residence.

Each modeled RNA moves once through the three stages. Activation aggregates
intervening rearrangements and factor release. Energy and cofactors are
implicit. Assume a small recognition cohort (one tenth the major U2 pool)
and 1 T residence, matching other synthetic maturation delays. The encounter
coefficient gives 1/T capture at 0.1 U of both factors. No measured kinetics.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_minor_tri as minor, transcription as tx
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
    tri: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    encounter = parameter(100 / (U * U * T), nonnegative=True)
    progression = parameter(1 / T, nonnegative=True)
    recruit = cycle(
        rate=encounter * precursor * recognition * tri,
        per_cycle=[spend(1, precursor), spend(1, recognition), form(1, assembled)],
        publish_extent=True,
    )
    activate = cycle(
        rate=progression * assembled,
        per_cycle=[spend(1, assembled), form(1, recognition), form(1, activated)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "minor_precursor", U)
recognition = cell.stock(nucleus, "minor_u11_u12_capacity", U)
pre_b = cell.stock(nucleus, "minor_pre_b_rna", U)
activated = cell.stock(nucleus, "minor_activated_rna", U)
supply = BackgroundRNA(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available, precursor=precursor,
)
assembly = MinorRecruitment(
    precursor=precursor, recognition=recognition, tri=minor.tri, assembled=pre_b, activated=activated,
)
parts: tuple[Component, ...] = (supply, assembly)
start: dict[Stock, Quantity] = {precursor: 0 * U, recognition: 0.1 * U, pre_b: 0 * U, activated: 0 * U}
