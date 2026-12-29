"""Recruit SRF to an optional subset of FOS promoters before ELK1.

OPM-P62753-P11831 conflates RPS6 with its kinase. PMID 8413226
identifies pp90RSK phosphorylation of SRF S103 in vitro and enhanced
SRE binding. Select nuclear RSK and one effective modified subunit per
preassembled SRF dimer. No ribosome phosphorylation or extra kinase.
Assume equal ELK1 binding after SRF capture and short-lived observation
before S103 removal. This subset excludes the cardiac T159 cohort.

Reassign 0.0005 U from l04_tox3.vacant to vacant below, keeping the
remaining sites under the resident-SRF approximation. Compare FOS
output at equal pS383 ELK1 and differing RSK. Each ternary state holds
one site, two SRF chains and one marked ELK1. Count one additional
phosphate for the S103P branch. Send all RNA to the same processing pool.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_elk1 as elk, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mettl1_s27 import rsk
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.nuclear_inventory import cell, nucleus


class SrfTransfer(MitfKinase):
    source = "Borrow nuclear METTL1 1/(U² T) phosphorylation scale."


class ElkDock(BAF45Binding):
    source = "PMID 7615093. Assume one pELK1 per loaded dimer at 1/(U T) with 2 T dwell."


class SreOutput(MNTTemplate):
    source = "Match FOS output per ternary complex from the resident SRF branch."


vacant, plain, marked = (
    cell.stock(nucleus, key, U) for key in ("fos_empty_sre", "free_srf_dimers", "s103p_srf_dimers")
)
parts: tuple[Component, ...] = (
    SrfTransfer(enzyme=rsk, before=plain, after=marked, atp=elk.atp_c, adp=elk.adp_c),
    elk.RemodelerAccess(pool=plain).named("srf_plain_dimer_access"),
    elk.RemodelerAccess(pool=vacant).named("fos_empty_sre_access"),
    # FOS element loading and EGR1 promoter loading (l04_egr1_sre) both draw marked dimers.
    elk.RemodelerAccess(pool=marked).named("srf_s103p_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, plain, marked)}
# Twofold association gain is assumed. Keep the existing 2 T residence.
loaded = {}
for label, factor, gain in (("plain", plain, 1), ("s103p", marked, 2)):
    docked = cell.stock(nucleus, f"fos_sre_srf_{label}", U)
    loaded[label] = docked
    active = cell.stock(nucleus, f"fos_sre_srf_{label}_pelk1", U)
    start.update({docked: 0 * U, active: 0 * U})
    parts += (
        elk.PromoterBinding(free=factor, vacant=vacant, bound=docked, opened=ac.opened,
                            closed=ac.closed, association=gain / (U * T)).named(f"sre_load_{label}"),
        ElkDock(scaffold=docked, partner=elk.marked, assembled=active).named(f"sre_elk1_{label}"),
        elk.RemodelerAccess(pool=docked).named(f"sre_docked_access_{label}"),
        SreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=elk.f.rna).named(f"sre_fos_{label}"),
    )
