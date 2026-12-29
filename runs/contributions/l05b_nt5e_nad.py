"""CD73 is the second ectoenzyme cutting outside NAD+, beside ENPP5.

R-HSA-8940070 (Reactome human release 99, "NT5E:Zn2+ hydrolyses NAD+",
Nicotinate metabolism; event references PMID:1637327, PMID:21933152 and
PMID:2129526; catalyst group NT5E P21589; read as data from the queue
packet). UniProt P21589 records CD73 as a surface enzyme with a broad
nucleotide panel, not only AMP.

What the cell already has, and what is new. Outside NAD+ exists as
`nad_outside`, declared by runs.contributions.l10_enpp5, and until now
exactly one enzyme drew on it: ENPP5 (EctoNadCleavage), which splits it
into `nmn_outside` and `amp_outside`. The surface CD73 sites
(`surface_nt5e_sites`, l10_nt5e) already hydrolyse AMP, dTMP, IMP, CMP,
GMP, FAD and FMN there and NMN in l06_nt5e_nmn and UMP in
l05_ump_outside, but not the NAD+ this event annotates. That is the gap
filled here. No stock is declared in this file: substrate, both products
and the enzyme sites all belong to other owners.

What limits the step, and what the next use sees. Two things. The
substrate is the one outside NAD+ pool, and ENPP5 and CD73 now compete
for it, so whichever has more surface capacity takes more of the same
material - the pool is no longer a private input to ENPP5. The second
limit is the CD73 site pool itself, which is read, not consumed, and is
shared with its whole monophosphate panel: NAD+ hydrolysis here rises
and falls with the same `surface_nt5e_sites` those reactions read, so
loading CD73 with its other substrates leaves less turnover for NAD+ and
the reverse. Downstream, the products go where the existing routes take
them: `nmn_outside` is the substrate CD73 then dephosphorylates to the
riboside in l06_nt5e_nmn, the only way extracellular NAD+ material
reaches the cytosolic salvage pool, and `amp_outside` is the pool CD73
turns into adenosine in l10_nt5e. So a second NAD+ cut feeds both the
riboside salvage route and the adenosine route at once.

Because outside NAD+ now has two spenders, the one share policy it
lacked is added in its owner's file, l10_enpp5, beside the stock - not
here.

Measured, borrowed, assumed. Measured: nothing new; no Km or kcat for
CD73 on NAD+ is applied, and none is invented. The measured CD73
monophosphate panel stays with l05_nt5e_nmn and l10_nt5e, where those
midpoints live. Borrowed: the dilute-limit bimolecular form and the
1/(U T) scale of l10_enpp5.EctoNadCleavage on the same substrate, so the
two competing routes are stated on one timescale and their ratio is the
only thing this file asserts. Assumed: that ratio. CD73 is given a fifth
of the ENPP5 coefficient, because NAD+ is one entry in a broad panel for
CD73 while NPP5 cleavage of NAD+ is the reaction that enzyme is
characterised by here; the factor is a replaceable estimate, not a
measurement, and it is the first number to replace. Water, protons and
the catalytic zinc are buffered. One NAD+ gives one NMN and one AMP,
counting the two nucleotide moieties as l10_enpp5 does. Illustrative,
not a prediction of extracellular NAD+ turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_enpp5 import nad, nmn
from runs.contributions.l10_nt5e import active, amp


class EctoNadHydrolysis(Component):
    """Outside NAD+ -> NMN + AMP at retained surface CD73 sites."""

    source = (
        "P21589 R-HSA-8940070, event references PMID 1637327, 21933152 and "
        "2129526. Sites are read and retained, substrate and products are "
        "counted together. Scale borrowed from l10_enpp5 on the same "
        "substrate; the fifth-of-ENPP5 coefficient is assumed, as no Km or "
        "kcat for CD73 on NAD+ is applied. Zinc, water and protons buffered."
    )
    sites: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * sites * nad,
                   per_cycle=[spend(1, nad), form(1, nmn), form(1, amp)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    EctoNadHydrolysis(sites=active, nad=nad, nmn=nmn,
                      amp=amp).named("l05b_nt5e_nad_hydrolysis"),
)
start: dict[Stock, Quantity] = {}
