"""Frame gauge of the signed moments (magmom sign).

Collinear DFT moments carry an arbitrary global sign per frame (time reversal): two frames whose
moments differ only by a global flip are physically identical, but enter a_i = median_j |m_i - m_j|
as large differences.  Before a_i is computed, every frame of an element pool is put in one gauge:

    s_f  = sign(sum of the element's moments in frame f)
           if the sum is exactly 0: sign of the element's largest-|m| site in the frame (first one on ties)
           if that is 0 too: +1
    m_i' = s_f * m_i

The neighbour lists and k_eff do not depend on the moments, so the gauge only changes the moment
differences.  The gauge is per element pool: only the moments of the pool's element enter s_f.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def frame_gauge_signs(moments: np.ndarray, frame_ids: np.ndarray) -> np.ndarray:
    """Sign s_f of every site's frame (+1 / -1), one value per site."""
    m = np.asarray(moments, float)
    frames = np.asarray(frame_ids)
    if m.shape != frames.shape:
        raise ValueError("moments and frame_ids must have the same shape")
    total = pd.Series(m).groupby(frames).sum()
    sign = np.sign(total)
    zero = sign == 0
    if zero.any():
        idxmax = pd.Series(np.abs(m)).groupby(frames).idxmax()
        sign[zero] = np.sign(m[idxmax[zero].to_numpy()])
        sign[sign == 0] = 1.0
    return sign.reindex(frames).to_numpy(float)


def gauge_moments(moments: np.ndarray, frame_ids: np.ndarray) -> np.ndarray:
    """Gauge-fixed moments m_i' = s_f * m_i."""
    return frame_gauge_signs(moments, frame_ids) * np.asarray(moments, float)
