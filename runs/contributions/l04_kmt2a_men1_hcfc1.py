"""Menin, then HCF-1, join the assembled KMT2A complex.

Reactome R-HSA-9821235 (release 99, nucleoplasm): HCFC1 or HCFC2
binds the MLL1:MEN1 complex. Yokoyama et al. 2004 (Mol Cell Biol
24:5639, PMID 15199122), purified human MLL: the roughly 1 MDa
complex shares SET1-type subunits, contains menin, and HCF-1 and
HCF-2 bind a conserved motif in the N-terminal MLL subunit. Loss of
menin lowers Hox expression. van Nuland et al. 2013 (Mol Cell Biol
33:2067, PMID 23508102) quantify SET1/MLL complex stoichiometry by
mass spectrometry. Its abstract gives no number used here. No
affinity or rate is taken.

Already present. Assembled KMT2A with WRAD writes K4me1 and me2
(l07_kmt2a), exchanges WRAD and is loaded at clock sites. Nuclear
menin, 1 U, joins the SMAD3:SMAD4 trimer (l07_men1_smad3).
Processed HCF-1 is an optional pool that bridges PPRC1 and NRF1 on
the TFB1M and TFB2M promoters (l03_hcfc1), binds THAP3 and is a
BAP1 substrate (l09_bap1_hcf). No MLL1:MEN1 complex existed, so the
menin step is added here as the needed input.

Model. One menin docks on one assembled KMT2A complex. One processed
HCF-1 then docks on the menin-bearing complex through the KMT2A
N-terminal subunit. Both steps reverse. Both docked forms keep the
plain K4 transfer scale, one SAM to SAH per transfer, so docking
moves catalytic capacity between forms without adding any.

What limits. HCF-1 is the limiting partner: it is absent unless
supplied, against about 1 U each of complex and menin. HCF-1 held
here is withheld from the TFB1M and TFB2M bridges, THAP3 and BAP1,
so mitochondrial transcription factor output falls as MLL1 takes
it. Menin held here leaves less for the SMAD3 trimer and its
SERPINE1 contact. Docked complexes are withheld from WRAD exchange,
AKAP8L and clock-site loading. Count each docked unit in the KMT2A,
menin and HCF-1 totals.

Assumed. Ordered docking, menin first, follows the event and is not
shown by the reference. HCFC2 has no stock and is unknown, not
zero. Docked forms escape first-order loss for their 2 T stay. Hox
loci are not in the cell, so no target-gene gain is given. No
tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l03_hcfc1 import hcf
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import K4Transfer, kmt2a, me0, me1, me2, sah, sam
from runs.contributions.l07_men1_smad3 import menin
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MeninDocking(BAF45Binding):
    source = (
        "PMID 15199122: menin is a component of the MLL complex. One "
        "menin per complex. Assume 1/(U T) contact and 2 T residence."
    )


class HcfDocking(BAF45Binding):
    source = (
        "R-HSA-9821235, PMID 15199122. One HCF-1 per menin-bearing "
        "complex. Assume 1/(U T) contact and 2 T residence."
    )


class DockedK4Transfer(K4Transfer):
    source = (
        "Assume menin and HCF-1 leave the SET domain rate unchanged: the "
        "l07_kmt2a 0.3/(U² T) scale with shared open-fraction access. "
        "The docked complex is the retained catalyst."
    )


with_menin, with_hcf = states = tuple(cell.stock(nucleus, key, U) for key in (
    "kmt2a_complex_men1", "kmt2a_complex_men1_hcfc1",
))
parts: tuple[Component, ...] = (
    MeninDocking(scaffold=kmt2a, partner=menin, assembled=with_menin).named("l04_kmt2a_men1_docking"),
    HcfDocking(scaffold=with_menin, partner=hcf, assembled=with_hcf).named("l04_kmt2a_men1_hcfc1_docking"),
    # Menin release and HCF-1 docking both draw the menin-bearing complex.
    # KMT2A, menin, HCF-1, the K4 states and SAM keep their owners' policies.
    RemodelerAccess(pool=with_menin).named("l04_kmt2a_men1_access"),
    *(DockedK4Transfer(enzyme=enzyme, substrate=before, product=after, donor=sam, spent=sah,
                       opened=ac.opened, closed=ac.closed).named(f"l04_{tag}_write_{label}")
      for tag, enzyme in (("kmt2a_men1", with_menin), ("kmt2a_men1_hcfc1", with_hcf))
      for label, before, after in (("me1", me0, me1), ("me2", me1, me2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
