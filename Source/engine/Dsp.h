// Technical Tape engine — per-sample building blocks
//
// Every block here has a twin in Tools/pipeline (refengine.py / dsp_shared.py); Tests/compare_engine.py
// checks that the C++ engine and the Python reference produce the same output.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace tt
{
//==============================================================================
/** Dot product with eight partial sums, so the compiler vectorises it without -ffast-math. */
inline float dot (const float* a, const float* b, int n) noexcept
{
    float acc[8] = {};
    int i = 0;
    for (; i + 8 <= n; i += 8)
        for (int k = 0; k < 8; ++k)
            acc[k] += a[i + k] * b[i + k];
    float s = ((acc[0] + acc[4]) + (acc[1] + acc[5])) + ((acc[2] + acc[6]) + (acc[3] + acc[7]));
    for (; i < n; ++i) s += a[i] * b[i];
    return s;
}

//==============================================================================
/** Direct-form FIR (the pre-emphasis estimate). */
class Fir
{
public:
    void setTaps (const std::vector<float>& taps)
    {
        h = taps;
        hist.assign (2 * h.size(), 0.0f);
        pos = 0;
    }
    void reset() { std::fill (hist.begin(), hist.end(), 0.0f); pos = 0; }

    float process (float x) noexcept
    {
        const size_t n = h.size();
        if (n == 0) return x;
        // history kept twice so the dot product never wraps
        pos = (pos == 0 ? n : pos) - 1;
        hist[pos] = hist[pos + n] = x;
        return dot (h.data(), hist.data() + pos, (int) n);
    }

private:
    std::vector<float> h, hist;
    size_t pos = 0;
};

//==============================================================================
/** Biquad, transposed direct form II with double state (the treble detector's weighting). */
class Biquad
{
public:
    void setCoefficients (const double* b, const double* a) noexcept
    {
        b0 = b[0]; b1 = b[1]; b2 = b[2]; a1 = a[1]; a2 = a[2];
    }
    void reset() noexcept { z1 = z2 = 0.0; }
    float process (float xf) noexcept
    {
        const double x = xf;
        const double y = b0 * x + z1;
        z1 = b1 * x - a1 * y + z2;
        z2 = b2 * x - a2 * y;
        return (float) y;
    }

    /** 2nd-order Butterworth high-pass at fc (RBJ form, Q = 1/sqrt 2), as Tools/pipeline/dsp_shared.py. */
    static void highPass (double fc, double fs, double* b, double* a) noexcept
    {
        const double w0 = 2.0 * 3.14159265358979323846 * fc / fs;
        const double cw = std::cos (w0), alpha = std::sin (w0) / (2.0 * (1.0 / std::sqrt (2.0)));
        const double a0 = 1.0 + alpha;
        b[0] = (1.0 + cw) / 2.0 / a0;
        b[1] = -(1.0 + cw) / a0;
        b[2] = (1.0 + cw) / 2.0 / a0;
        a[0] = 1.0;
        a[1] = -2.0 * cw / a0;
        a[2] = (1.0 - alpha) / a0;
    }

    /** 2nd-order Butterworth low-pass at fc (RBJ form), as Tools/pipeline/dsp_shared.py. */
    static void lowPass (double fc, double fs, double* b, double* a) noexcept
    {
        const double w0 = 2.0 * 3.14159265358979323846 * fc / fs;
        const double cw = std::cos (w0), alpha = std::sin (w0) / (2.0 * (1.0 / std::sqrt (2.0)));
        const double a0 = 1.0 + alpha;
        b[0] = (1.0 - cw) / 2.0 / a0;
        b[1] = (1.0 - cw) / a0;
        b[2] = (1.0 - cw) / 2.0 / a0;
        a[0] = 1.0;
        a[1] = -2.0 * cw / a0;
        a[2] = (1.0 - alpha) / a0;
    }

private:
    double b0 = 1.0, b1 = 0.0, b2 = 0.0, a1 = 0.0, a2 = 0.0, z1 = 0.0, z2 = 0.0;
};

//==============================================================================
/** Integer delay line with fixed capacity. */
class Delay
{
public:
    void setLength (int samples) { len = std::max (0, samples); buf.assign ((size_t) len + 1, 0.0f); pos = 0; }
    void reset() { std::fill (buf.begin(), buf.end(), 0.0f); pos = 0; }
    float process (float x) noexcept
    {
        if (len == 0) return x;
        buf[pos] = x;
        pos = pos + 1 == buf.size() ? 0 : pos + 1;
        return buf[pos];
    }
    int length() const noexcept { return len; }

private:
    std::vector<float> buf;
    size_t pos = 0;
    int len = 0;
};

//==============================================================================
/** How loud the source is, for auto gain: K-weighted (ITU-R BS.1770) mean square over channels, in 100 ms
    blocks, gated over the last 30 s (blocks under -70 dB left out, then those 10 dB under the rest's mean),
    dB re full scale as Tools/pipeline/dsp_shared.gated_loudness_db. Held through silence. Until it has heard
    kWarmS of signal it follows at once (a fresh instance finds the level within a block or two); after that
    it moves at most kSlowDbPerS. The long window is so that auto gain stays put through a song's sections,
    leaving the tape's own squeeze of the loud ones alone, and still follows a real change of level (an
    upstream fader, another song) within 15-20 s. Allocates in prepare() only. */
class SourceLoudness
{
public:
    static constexpr double kBlockS = 0.1, kWindowS = 30.0, kWarmS = 2.0;
    static constexpr double kSlowDbPerS = 2.0, kAbsGateDb = -70.0, kRelGateDb = -10.0;

    void prepare (double fs, int channels, float startDb)
    {
        ch = std::max (1, channels);
        stage.assign ((size_t) ch * 2, {});
        // BS.1770 pre-filter (high shelf) and RLB high-pass, for any rate (as libebur128 derives them)
        {
            const double f0 = 1681.974450955533, G = 3.999843853973347, Q = 0.7071752369554196;
            const double K = std::tan (3.14159265358979323846 * f0 / fs);
            const double Vh = std::pow (10.0, G / 20.0), Vb = std::pow (Vh, 0.4996667741545416);
            const double a0 = 1.0 + K / Q + K * K;
            shelfB[0] = (Vh + Vb * K / Q + K * K) / a0;
            shelfB[1] = 2.0 * (K * K - Vh) / a0;
            shelfB[2] = (Vh - Vb * K / Q + K * K) / a0;
            shelfA[1] = 2.0 * (K * K - 1.0) / a0;
            shelfA[2] = (1.0 - K / Q + K * K) / a0;
        }
        {
            const double f0 = 38.13547087602444, Q = 0.5003270373238773;
            const double K = std::tan (3.14159265358979323846 * f0 / fs);
            const double a0 = 1.0 + K / Q + K * K;
            hpA[1] = 2.0 * (K * K - 1.0) / a0;
            hpA[2] = (1.0 - K / Q + K * K) / a0;
        }
        blockLen = std::max (1, (int) std::lround (kBlockS * fs));
        blocks.assign ((size_t) std::lround (kWindowS / kBlockS), 0.0);
        slow = kSlowDbPerS * kBlockS;
        warmBlocks = (int) std::lround (kWarmS / kBlockS);
        levelDb = startDb;
        reset();
    }

    /** Back to silence; the level read so far is kept. */
    void reset() noexcept
    {
        for (auto& st : stage) st = {};
        std::fill (blocks.begin(), blocks.end(), 0.0);
        acc = 0.0;
        accN = 0;
        pos = 0;
        heard = 0;
    }

    /** One block of the source, channel-major (x[c][i]). */
    void process (const std::vector<std::vector<float>>& x, int channels, int n) noexcept
    {
        const int nc = std::min (channels, ch);
        for (int i = 0; i < n; ++i)
        {
            double sq = 0.0;
            for (int c = 0; c < nc; ++c)
            {
                const double y = filter (c, (double) x[(size_t) c][(size_t) i]);
                sq += y * y;
            }
            acc += sq / (double) nc;
            if (++accN == blockLen)
                endBlock();
        }
    }

    float levelDbNow() const noexcept { return levelDb; }

private:
    struct Stage { double z1 = 0.0, z2 = 0.0; };

    double filter (int c, double x) noexcept
    {
        Stage& s1 = stage[(size_t) c * 2];
        double y = shelfB[0] * x + s1.z1;
        s1.z1 = shelfB[1] * x - shelfA[1] * y + s1.z2;
        s1.z2 = shelfB[2] * x - shelfA[2] * y;
        Stage& s2 = stage[(size_t) c * 2 + 1];
        const double v = y;
        y = v + s2.z1;
        s2.z1 = -2.0 * v - hpA[1] * y + s2.z2;
        s2.z2 = v - hpA[2] * y;
        return y;
    }

    void endBlock() noexcept
    {
        blocks[pos] = acc / (double) accN;
        pos = pos + 1 == blocks.size() ? 0 : pos + 1;
        acc = 0.0;
        accN = 0;
        const double absGate = std::pow (10.0, kAbsGateDb / 10.0);
        double sum = 0.0;
        int k = 0;
        for (double p : blocks)
            if (p > absGate) { sum += p; ++k; }
        if (k == 0) return;                                   // silence: hold
        const double relGate = sum / k * std::pow (10.0, kRelGateDb / 10.0);
        double sum2 = 0.0;
        int k2 = 0;
        for (double p : blocks)
            if (p > absGate && p > relGate) { sum2 += p; ++k2; }
        const double target = 10.0 * std::log10 (sum2 / std::max (1, k2));
        if (blocks[(pos + blocks.size() - 1) % blocks.size()] > absGate) ++heard;
        levelDb = heard <= warmBlocks ? (float) target
                                      : (float) std::clamp (target, (double) levelDb - slow, (double) levelDb + slow);
    }

    int ch = 1, blockLen = 4800, warmBlocks = 20, accN = 0, heard = 0;
    size_t pos = 0;
    double shelfB[3] {}, shelfA[3] {}, hpA[3] {};
    double acc = 0.0, slow = 0.2;
    std::vector<Stage> stage;
    std::vector<double> blocks;
    float levelDb = -22.0f;
};

/** The look-ahead peak detector of the pre-emphasised signal:
    max(analytic envelope, |x|) -> sliding max over A -> moving average over A -> exponential release.
    With an energy window W > 0 the envelope is sqrt(2 * mean(x^2)) over the last W samples instead (a sine
    reads its peak), mixed with peakMix of the peak envelope. The caller reads the result advance() samples
    late: (W - 1) / 2, so that the window is centred, or as much of it as its look-ahead allows (maxAdvance);
    the peak envelope is delayed by the same, so it keeps all of its look-ahead whatever the window.
    Same as refengine.detector(). prepare() allocates only beyond what an earlier prepare() did. */
class Detector
{
public:
    void prepare (int lookAhead, float releaseCoef, int rmsWindow = 0, float peakMix = 0.0f, int maxAdvance = 1 << 30)
    {
        A = std::max (1, lookAhead);
        rel = releaseCoef;
        W = std::max (0, rmsWindow);
        mix = W > 0 ? std::clamp (peakMix, 0.0f, 1.0f) : 0.0f;
        H = W > 0 ? std::min ((W - 1) / 2, std::max (0, maxAdvance)) : 0;
        envRing.assign ((size_t) A, 0.0f);
        maxRing.assign ((size_t) A, 0.0f);
        sqRing.assign ((size_t) std::max (W, 1), 0.0);
        pkRing.assign ((size_t) std::max (H, 1), 0.0f);
        reset();
    }

    void reset()
    {
        for (auto& c : hs) c = {};
        x1 = 0.0f;
        std::fill (envRing.begin(), envRing.end(), 0.0f);
        std::fill (maxRing.begin(), maxRing.end(), 0.0f);
        std::fill (sqRing.begin(), sqRing.end(), 0.0);
        std::fill (pkRing.begin(), pkRing.end(), 0.0f);
        pos = 0;
        sqPos = 0;
        pkPos = 0;
        sum = 0.0;
        sqSum = 0.0;
        prev = 0.0f;
    }

    int advance() const noexcept { return H; }

    float process (float x) noexcept
    {
        float env;
        if (W > 0)
        {
            const double sq = (double) x * (double) x;      // exact: the running sum adds and takes off the same
            sqSum += sq - sqRing[sqPos];
            sqRing[sqPos] = sq;
            sqPos = sqPos + 1 == (size_t) W ? 0 : sqPos + 1;
            env = (float) std::sqrt (std::max (0.0, 2.0 * sqSum / (double) W));
            if (mix > 0.0f)
            {
                float pk = peakEnvelope (x);
                if (H > 0)
                {
                    const float d = pkRing[pkPos];
                    pkRing[pkPos] = pk;
                    pkPos = pkPos + 1 == (size_t) H ? 0 : pkPos + 1;
                    pk = d;
                }
                env = (1.0f - mix) * env + mix * pk;
            }
        }
        else
        {
            env = peakEnvelope (x);
        }
        envRing[pos] = env;
        float sm = 0.0f;                                   // sliding max over the last A (A <= 80)
        for (float v : envRing) sm = v > sm ? v : sm;
        sum += (double) sm - (double) maxRing[pos];        // moving average over the last A maxima
        maxRing[pos] = sm;
        pos = pos + 1 == envRing.size() ? 0 : pos + 1;
        const float ma = (float) (sum / (double) A);
        prev = ma > prev * rel ? ma : prev * rel;
        return std::max (prev, 1e-6f);
    }

private:
    /** max(analytic envelope, |x|): Hilbert pair, chain 0 taken one sample later. */
    float peakEnvelope (float x) noexcept
    {
        float i = x, q = x;
        for (int s = 0; s < 4; ++s) i = hs[s].process (i, kA2[0][s]);
        for (int s = 0; s < 4; ++s) q = hs[4 + s].process (q, kA2[1][s]);
        const float iDel = x1;
        x1 = i;
        return std::max (std::sqrt (iDel * iDel + q * q), std::abs (x));
    }

    struct Section
    {
        float x1 = 0, x2 = 0, y1 = 0, y2 = 0;
        float process (float x, float a2) noexcept
        {
            const float y = a2 * (x + y2) - x2;
            x2 = x1; x1 = x;
            y2 = y1; y1 = y;
            return y;
        }
    };
    static constexpr float kA2[2][4] = {
        { 0.6923878f * 0.6923878f, 0.9360654322959f * 0.9360654322959f, 0.9882295226860f * 0.9882295226860f, 0.9987488452737f * 0.9987488452737f },
        { 0.4021921162426f * 0.4021921162426f, 0.8561710882420f * 0.8561710882420f, 0.9722909545651f * 0.9722909545651f, 0.9952884791278f * 0.9952884791278f } };

    Section hs[8];
    float x1 = 0.0f;
    int A = 1, W = 0, H = 0;
    float rel = 0.0f, mix = 0.0f;
    std::vector<float> envRing, maxRing, pkRing;
    std::vector<double> sqRing;
    size_t pos = 0, sqPos = 0, pkPos = 0;
    double sum = 0.0, sqSum = 0.0;
    float prev = 0.0f;
};

//==============================================================================
/** x2 interpolation stage: zero-stuff then 2 * FIR (as dsp_shared.upsample). Polyphase. */
class UpStage
{
public:
    void setTaps (const double* taps, int numTaps)
    {
        ph[0].clear(); ph[1].clear();
        for (int i = 0; i < numTaps; ++i)
            ph[i & 1].push_back ((float) (2.0 * taps[i]));
        len = (int) std::max (ph[0].size(), ph[1].size());
        ph[1].resize ((size_t) len, 0.0f);
        ph[0].resize ((size_t) len, 0.0f);
        hist.assign (2 * (size_t) len, 0.0f);
        pos = 0;
    }
    void reset() { std::fill (hist.begin(), hist.end(), 0.0f); pos = 0; }

    /** One input sample in, two output samples out. */
    void process (float x, float* out2) noexcept
    {
        pos = (pos == 0 ? (size_t) len : pos) - 1;
        hist[pos] = hist[pos + (size_t) len] = x;
        const float* s = hist.data() + pos;
        out2[0] = dot (ph[0].data(), s, len);
        out2[1] = dot (ph[1].data(), s, len);
    }

private:
    std::vector<float> ph[2], hist;
    size_t pos = 0;
    int len = 0;
};

/** /2 decimation stage: FIR then keep even samples (as dsp_shared.downsample), in polyphase form:
    y[k] = sum_j h[2j] x[2k-2j] + sum_j h[2j+1] x[2k-2j-1]. Each phase keeps only the span of its
    non-zero taps (a half-band's odd phase is its centre tap alone). */
class DownStage
{
public:
    void setTaps (const double* taps, int numTaps)
    {
        for (int q = 0; q < 2; ++q)
        {
            std::vector<float> c;
            for (int i = q; i < numTaps; i += 2) c.push_back ((float) taps[i]);
            int a = 0, b = (int) c.size();
            // a half-band's zero taps are exact zeros by design
            while (a < b && std::fpclassify (c[(size_t) a]) == FP_ZERO) ++a;
            while (b > a && std::fpclassify (c[(size_t) b - 1]) == FP_ZERO) --b;
            off[q] = a;
            ph[q].assign (c.begin() + a, c.begin() + b);
            len[q] = (int) ph[q].size();
            cap[q] = std::max (1, off[q] + len[q]);
            hist[q].assign (2 * (size_t) cap[q], 0.0f);
            pos[q] = 0;
        }
    }
    void reset() { for (int q = 0; q < 2; ++q) { std::fill (hist[q].begin(), hist[q].end(), 0.0f); pos[q] = 0; } }

    /** Two input samples in (the even one first), one output sample out. */
    float process (float even, float odd) noexcept
    {
        push (0, even);                                  // E[j] = even sample k-j
        const float y = dot (ph[0].data(), hist[0].data() + pos[0] + off[0], len[0])
                      + dot (ph[1].data(), hist[1].data() + pos[1] + off[1], len[1]);   // O[j] = odd sample k-1-j
        push (1, odd);
        return y;
    }

private:
    void push (int q, float x) noexcept
    {
        pos[q] = (pos[q] == 0 ? (size_t) cap[q] : pos[q]) - 1;
        hist[q][pos[q]] = hist[q][pos[q] + (size_t) cap[q]] = x;
    }
    std::vector<float> ph[2], hist[2];
    size_t pos[2] = {};
    int off[2] = {}, len[2] = {}, cap[2] = { 1, 1 };
};

//==============================================================================
/** Ring of recent values of a base-rate signal, read back with linear interpolation (the detector
    level, read at the fractional input time of each oversampled sample). */
class History
{
public:
    void prepare (int capacity) { buf.assign ((size_t) capacity, 0.0f); n = 0; }
    void reset() { std::fill (buf.begin(), buf.end(), 0.0f); n = 0; first = 0.0f; }
    void push (float v) noexcept
    {
        if (n == 0) first = v;
        buf[(size_t) (n % (int64_t) buf.size())] = v;
        ++n;
    }
    /** Value at base time t (samples since the start; fractional), clamped to what exists. */
    float at (double t) const noexcept
    {
        if (t <= 0.0) return n > 0 ? first : 0.0f;
        const double last = (double) (n - 1);
        if (t >= last) return buf[(size_t) ((n - 1) % (int64_t) buf.size())];
        const int64_t i = (int64_t) t;
        const float fr = (float) (t - (double) i);
        const float a = buf[(size_t) (i % (int64_t) buf.size())], b = buf[(size_t) ((i + 1) % (int64_t) buf.size())];
        return a + fr * (b - a);
    }
    int64_t count() const noexcept { return n; }

private:
    std::vector<float> buf;
    int64_t n = 0;
    float first = 0.0f;
};

} // namespace tt
