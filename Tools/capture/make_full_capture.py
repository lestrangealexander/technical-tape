#!/usr/bin/env python3
"""Everything one model needs in one file: the main capture, then a mix at two levels.

For capturing more settings of a machine whose tapes and speeds already have models (15 ips at each
bias, valve in and out): played twice per setting, as calibrated and as the hot pass, it gives the
sweeps, tones, pink noise and flutter tone of the main capture (unchanged, so the pipeline reads that
part as it always has) and the mix at four levels onto the tape (-10 and 0 dB in the normal pass,
about +12 and +22 dB in a hot pass ~22 dB hotter). One session, so no drift between the parts, and
each music block's level comes from the main capture's own analysis.

  0:00.000  the main capture (Tools/capture/make_capture.py at 96 kHz, sample for sample), 5:33.249
  5:34.249  sync markers (3 chirps)
  5:36.969  MUSIC at 0 dB: three 8 s excerpts of the mix (from 4.16, 23.92 and 43.68 s of its 60 s,
            the excerpts the music fit scores), 0.4 s of silence between them
  6:03.569  MUSIC at -10 dB: the same
  6:29.769  sync markers (3 chirps), then 3 s of silence
  6:34.089  end

The mix is taken sample for sample from the digital bounce of the music capture
(Tools/capture/make_music_capture.py, the music at 0:30-1:30), 10 ms fades at the cuts.
96 kHz, 24-bit, mono.

usage: make_full_capture.py <music bounce.wav> <out.wav> [out.json]
"""
import json
import math
import sys

import numpy as np
from scipy.io import wavfile

import make_capture as mc

FS_OUT = 96000
BOUNCE_MUSIC_S = 30.0                    # where the mix starts in the music bounce
EXCERPTS_S = (4.16, 23.92, 43.68)        # within the mix: the music fit's excerpts (build.MUSIC_EXCERPTS)
EXCERPT_LEN_S = 8.0
EXCERPT_GAP_S = 0.4
LEVELS_DB = (0.0, -10.0)                 # the music blocks, re the bounce
FADE_S = 0.010


def main_capture_48k():
    """The main capture's signal at 48 kHz, exactly as make_capture.main builds it."""
    parts = [mc.silence(2.0), mc.tone(1000, 30.0, 0.0), mc.silence(2.0), mc.marker_burst(), mc.silence(2.0)]
    for vu in range(-30, 13, 3):
        parts += [mc.sweep(10.0, 22000.0, 12.0, vu), mc.silence(3.0)]
    for i, vu in enumerate((-20, -10, 0, 3)):
        parts += [mc.pink(8.0, vu, 100 + i), mc.silence(2.0)]
    parts += [mc.tone(3150, 20.0, -10.0), mc.silence(2.0), mc.marker_burst(), mc.silence(3.0)]
    return np.concatenate(parts)


def read_bounce(path):
    fs, d = wavfile.read(path)
    assert fs == FS_OUT, f'the bounce must be at {FS_OUT} Hz (it is {fs})'
    scale = {np.dtype('int16'): 2 ** 15, np.dtype('int32'): 2 ** 31}.get(d.dtype, 1.0)
    d = d.astype(np.float64) / scale
    return d.mean(axis=1) if d.ndim > 1 else d


def excerpt(mix, start_s):
    a = int(round((BOUNCE_MUSIC_S + start_s) * FS_OUT))
    x = mix[a:a + int(round(EXCERPT_LEN_S * FS_OUT))].copy()
    n = int(FADE_S * FS_OUT)
    ramp = 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, n))
    x[:n] *= ramp
    x[-n:] *= ramp[::-1]
    return x


def main(bounce, out_wav, out_json=None):
    mix = read_bounce(bounce)
    main_part = mc.upsample_from_48k(main_capture_48k(), FS_OUT)
    marker = mc.upsample_from_48k(np.concatenate([mc.marker_burst(), mc.silence(0.05)]), FS_OUT)
    sil = lambda s: np.zeros(int(round(s * FS_OUT)))          # noqa: E731
    parts, cues = [], []
    pos = 0

    def add(x, label=None, level=None, kind=None, **extra):
        nonlocal pos
        if label:
            cues.append(dict({'start_sample': pos, 'start_s': round(pos / FS_OUT, 4), 'length_s': round(len(x) / FS_OUT, 4),
                              'section': label, 'level': level, 'kind': kind}, **extra))
        parts.append(x)
        pos += len(x)

    add(main_part, 'The main capture (make_capture.py at 96 kHz)', None, 'main')
    add(sil(1.0))
    add(marker, 'Sync markers (3 chirps)', '-6 VU', 'sync')
    add(sil(1.0))
    for lv in LEVELS_DB:
        g = 10 ** (lv / 20)
        for k, st in enumerate(EXCERPTS_S):
            add(sil(EXCERPT_GAP_S))
            add(g * excerpt(mix, st), f'Music at {lv:+.0f} dB, excerpt {k + 1}', f'{lv:+.0f} dB re the bounce', 'music',
                bounce_start_s=BOUNCE_MUSIC_S + st, level_db=lv)
        add(sil(EXCERPT_GAP_S + 1.0))
    add(marker, 'Sync markers (3 chirps)', '-6 VU', 'sync')
    add(sil(3.0), 'Silence (end)', None, 'silence')
    x = np.concatenate(parts)
    peak = float(np.max(np.abs(x)))
    assert peak < 0.99, peak
    mc.write_wav24(out_wav, x, FS_OUT)
    meta = {'sample_rate_hz': FS_OUT, 'bits': 24, 'channels': 1, 'duration_s': round(len(x) / FS_OUT, 3),
            'peak_dbfs': round(20 * math.log10(peak), 2), 'main_capture_samples': len(main_part), 'cues': cues}
    if out_json:
        json.dump(meta, open(out_json, 'w'), indent=1)
    for c in cues:
        m, s = divmod(c['start_s'], 60)
        print(f'{int(m)}:{s:06.3f}  {c["section"]}' + (f' ({c["level"]})' if c['level'] else ''))
    print(f'{meta["duration_s"]} s, peak {meta["peak_dbfs"]} dBFS')


if __name__ == '__main__':
    main(*sys.argv[1:4])
