"""One active KDM4A pool processes both K9 and K36 on H3.

R-HSA-4724279 counts the initiator, hence Me2K10 corresponds to
mature H3K9me2. PMID 16603238 and PMC3308871 support both positions
and preference for K9me3 over K9me2 in human enzyme peptide assays.
K36 kinetic constants were poorly resolved. Retain the KDM4B model's
provisional weights. KDM4B/C/D already have independent K9 reactions.

Increasing free K9me2 makes K9me1 available for GLP while slowing K36
turnover by the same enzyme, shifting DNMT docking opportunities.
The two old independent K36 steps are replaced. Four extents together
count 2-oxoglutarate use and formaldehyde production by KDM4A.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l03_bbox1 as carbon, l07_kdm4a as k36
from runs.contributions.l07_kdm4b import DualDemethylase, me1, me2, me3
from runs.contributions.l08_nadc3 import l2hg


class Kdm4aCompetition(DualDemethylase):
    source = (
        "O75164. Borrow KDM4B 0.5/T at unit ketoacid, twofold trimethyl "
        "preference, threefold K9 preference and buffered oxygen and iron."
    )


erase = Kdm4aCompetition(
    enzyme=k36.kdm4a, tri9=me3, di9=me2, mono9=me1,
    tri36=k36.me3, di36=k36.me2, mono36=k36.me1,
    keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, carbon=k36.released,
    # L-2-hydroxyglutarate inhibits KDM4A as it does KDM4B (see l07_kdm4b).
    inhibitor=l2hg,
)
parts: tuple[Component, ...] = (erase,)
start: dict[Stock, Quantity] = {}
