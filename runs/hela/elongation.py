"""Fluorescence of elongating nascent chains after bleaching or initiation arrest.

Geometry and acquisition in Pichon et al., doi:10.1083/jcb.201605024.
Uniform steady initiation and deterministic translocation along an ORF
imply constant density of ribosomes in position. A nascent chain is dim
until epitopes emerge and disappears immediately on release. Untranslated
flanking sequence and selection peptide *before* the tag cancel. These
formulas are a reporter observation model, not a fitted cellular ATP cost.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Reporter:
    tail_aa: float
    tag_aa: float = 4123./3.  # article's nominal geometry, sensitivity 1419 aa
    emergence_aa: float = 0.  # assumed delay, scenarios shift the visible region

    def integrated_signal(self,position):
        """Integral of a linear label ramp followed by full brightness."""
        x=np.maximum(np.asarray(position)-self.emergence_aa,0.)
        return np.minimum(x,self.tag_aa)**2/(2.*self.tag_aa)+np.maximum(x-self.tag_aa,0.)

    def remaining(self,seconds,speed):
        """Pre-existing epitope signal that has yet to leave the reporter."""
        t=np.asarray(seconds,dtype=float)
        if (not np.all(np.isfinite(t)) or np.any(t<0)
                or not np.isfinite(speed) or speed<=0 or self.tag_aa<=0
                or self.tail_aa<0 or not 0<=self.emergence_aa<self.tag_aa+self.tail_aa):
            raise ValueError("Give positive elongation, supported lengths and nonnegative times")
        end=self.tail_aa+self.tag_aa
        # Those chains that have advanced past the stop have released all
        # old epitopes. Surviving old labels are the integral up to end−vt.
        return self.integrated_signal(end-speed*t)/self.integrated_signal(end)

    def recovery(self,seconds,speed,postbleach=0.):
        """Steady replacement after photobleaching, relative to prebleach."""
        if not 0<=postbleach<1:
            raise ValueError("Postbleach fraction must be in [0,1)")
        return 1.-(1.-postbleach)*self.remaining(seconds,speed)

    def runoff(self,seconds,speed):
        """After a step loss of initiation at the start of the tag.

        Remaining chains are brighter as they advance. The vacant portion
        at the start has length vt and would carry a position-dependent
        fraction of the original labels. Spontaneous loss need not be a
        synchronized step, and alignment to the last frame is different.
        """
        end=self.tail_aa+self.tag_aa
        x=np.clip(speed*np.asarray(seconds),0.,end)
        return 1.-self.integrated_signal(x)/self.integrated_signal(end)


# Reporter contains mouse Ki67 and hygromycin downstream of the tag.
KI67=Reporter((9531.+1023.)/3.)
# Puro–P2A precedes the fluorescent region of the endogenous allele.
POLR2A=Reporter(5910./3.)
