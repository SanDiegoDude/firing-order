// =============================================================================
//  FIRING ORDER  -  a physically based engine sound simulator in pure C++17
//  SPDX-License-Identifier: MIT
// =============================================================================
//
//  There are no audio samples and no third-party libraries in here. Every sound
//  is the by-product of a small engine simulation that runs 96,000 times a second:
//
//    * each cylinder has a real volume, pressure, temperature and gas mass
//    * valves / ports open by crank angle and let gas flow through them
//    * fuel burns over a range of crank angle, which pushes the piston
//    * pressure waves travel along headers, collectors, mufflers and tailpipes,
//      reflect at every joint, and steepen into the "rasp" of a loud exhaust
//    * the crankshaft, clutch, gearbox and car are what set the RPM
//
//  So the V8 burble comes from the firing order, the boxer rumble from unequal
//  headers, and the lumpy idle from exhaust gas diluting the next charge.
//
//  BUILD
//    Linux     g++ -O2 -std=c++17 firing-order.cpp -o firing-order -pthread -ldl
//    macOS     clang++ -O2 -std=c++17 firing-order.cpp -o firing-order -framework AudioToolbox
//    Windows   cl /O2 /std:c++17 /EHsc /utf-8 firing-order.cpp           (Visual Studio)
//              g++ -O2 -std=c++17 firing-order.cpp -o firing-order.exe -static -lwinmm   (MinGW)
//    (always build with optimisation on; a debug build may be too slow for live audio)
//
//  RUN
//    firing-order                              interactive, live sound
//    firing-order --list                       list the engines
//    firing-order --render 3 out.wav 30        render engine 3 to a WAV, 30 seconds
//    firing-order --render-all folder 30       render every engine
//
//    firing-order --test                       check every engine on this computer
//
//  ADD YOUR OWN ENGINE: see makeEngines(), section 5. Loudness is set automatically.
// =============================================================================

#if defined(_WIN32)
  #ifndef NOMINMAX
  #define NOMINMAX
  #endif
  #ifndef WIN32_LEAN_AND_MEAN
  #define WIN32_LEAN_AND_MEAN
  #endif
  #include <windows.h>
  #include <mmsystem.h>
  #ifdef _MSC_VER
    #pragma comment(lib, "winmm.lib")
    #pragma comment(lib, "user32.lib")
  #endif
#else
  #include <dlfcn.h>
  #include <fcntl.h>
  #include <signal.h>
  #include <termios.h>
  #include <unistd.h>
  #if defined(__APPLE__)
    #include <AudioToolbox/AudioToolbox.h>
  #endif
#endif
#if defined(__SSE2__) || defined(_M_X64)
  #include <xmmintrin.h>
  #define HAS_SSE 1
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

// =============================================================================
//  1. CONSTANTS AND SMALL HELPERS
// =============================================================================

constexpr double PI   = 3.14159265358979323846;
constexpr int    RATE = 48000;            // output sample rate
constexpr double SR   = RATE * 2.0;       // simulation rate (2x oversampled)
constexpr double DT   = 1.0 / SR;

constexpr double PATM = 101325.0;         // Pa
constexpr double RGAS = 287.0;            // J/(kg K)
constexpr double GAM  = 1.33;             // heat capacity ratio (hot-gas average)

static double clampd(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }
static double smooth01(double x) { x = clampd(x, 0, 1); return x * x * (3 - 2 * x); }
static double lpCoef(double fc, double sr = SR) { return 1.0 - std::exp(-2 * PI * fc / sr); }

// Very small numbers make CPUs crawl; tell the CPU to round them to zero.
static void flushDenormals() {
#ifdef HAS_SSE
    _mm_setcsr(_mm_getcsr() | 0x8040);
#endif
}

struct Rng {
    uint32_t s = 0x9E3779B9u;
    uint32_t next() { s ^= s << 13; s ^= s >> 17; s ^= s << 5; return s; }
    double uni()   { return next() * (1.0 / 4294967296.0); }       // 0..1
    double bi()    { return uni() * 2.0 - 1.0; }                    // -1..1
    double gauss() { return (uni() + uni() + uni() + uni() - 2.0) * 1.732; }
};

struct OnePole {                                                    // 6 dB/oct low-pass
    double a = 1, z = 0;
    void   set(double fc, double sr = SR) { a = lpCoef(fc, sr); }
    double lp(double x) { z += a * (x - z); return z; }
    double hp(double x) { z += a * (x - z); return x - z; }
};

struct Biquad {
    double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0, z1 = 0, z2 = 0;
    void lowShelf(double f, double dB, double sr) {          // parts build: RBJ low shelf, S = 1
        const double A = std::pow(10, dB / 40), w = 2 * PI * f / sr, c = std::cos(w), al = std::sin(w) / 2 * std::sqrt(2.0), t = 2 * std::sqrt(A) * al;
        const double a0 = (A + 1) + (A - 1) * c + t;
        b0 = A * ((A + 1) - (A - 1) * c + t) / a0; b1 = 2 * A * ((A - 1) - (A + 1) * c) / a0; b2 = A * ((A + 1) - (A - 1) * c - t) / a0;
        a1 = -2 * ((A - 1) + (A + 1) * c) / a0; a2 = ((A + 1) + (A - 1) * c - t) / a0;
    }
    void bandpass(double f, double q, double sr) {
        double w = 2 * PI * f / sr, al = std::sin(w) / (2 * q), a0 = 1 + al;
        b0 = al / a0; b1 = 0; b2 = -b0; a1 = -2 * std::cos(w) / a0; a2 = (1 - al) / a0;
    }
    void lowpass(double f, double q, double sr) {
        double w = 2 * PI * f / sr, al = std::sin(w) / (2 * q), a0 = 1 + al, c = std::cos(w);
        b1 = (1 - c) / a0; b0 = b2 = b1 / 2; a1 = -2 * c / a0; a2 = (1 - al) / a0;
    }
    double run(double x) {
        double y = b0 * x + z1;
        z1 = b1 * x - a1 * y + z2;
        z2 = b2 * x - a2 * y;
        return y;
    }
};

struct Delay {
    std::vector<float> buf;
    size_t mask = 0, w = 0;
    void init(double maxSamples) {
        size_t n = 16;
        while (n < static_cast<size_t>(maxSamples) + 8) n <<= 1;
        buf.assign(n, 0.0f); mask = n - 1; w = 0;
    }
    void write(double x) { buf[w & mask] = static_cast<float>(x); ++w; }
    double read(double d) const {                                   // d >= 1
        size_t i = static_cast<size_t>(d);
        double f = d - static_cast<double>(i);
        return buf[(w - i) & mask] * (1 - f) + buf[(w - i - 1) & mask] * f;
    }
};

// =============================================================================
//  2. PIPES: one-dimensional pressure waves running in both directions
// =============================================================================

struct Pipe {
    Delay fwd, bwd;                 // fwd runs away from the engine, bwd runs back
    OnePole lossF, lossB;           // wall friction eats the high frequencies
    double D = 10;                  // travel time in samples
    double S = 1e-3, Z = 1, Y = 1;  // area, impedance, admittance
    double g = 1;                   // broadband loss
    double steep = 0, shF = 0;      // wave steepening (loud peaks travel faster)
    double outF = 0, outB = 0;      // what arrives at the far end / the engine end

    void init(double len, double area, double c, double rho, double lossHz, double gain, double steepness) {
        S = area; Z = rho * c / S; Y = 1 / Z;
        D = std::max(3.0, len / c * SR);
        fwd.init(D * 1.5 + 8); bwd.init(D * 1.5 + 8);
        lossF.set(lossHz); lossB.set(lossHz);
        g = gain; steep = steepness;
    }
    void arrive(double speed) {     // speed: relative speed of sound (hot gas is faster)
        double d = D / speed;
        // Finite-amplitude waves: crests catch up with troughs and form shock fronts.
        double k = clampd(outF * 8.9e-6 * steep, -0.14, 0.14);
        shF += 0.25 * (k - shF);
        outF = lossF.lp(fwd.read(std::max(1.0, d * (1 - shF)))) * g;
        outB = lossB.lp(bwd.read(std::max(1.0, d))) * g;
    }
    void send(double inF, double inB) { fwd.write(inF); bwd.write(inB); }
};

// Gas flow through a valve between a volume (cylinder) and the end of a pipe.
// Solved implicitly, so it stays stable no matter how far the valve is open.
// Returns mass flow out of the volume in kg/s; Upipe is the flow entering the pipe.
static inline double valveFlow(double Pc, double Tc, double V, double Pp, double Tp,
                               double Z, double A, double& Upipe) {
    if (Pp < 0.1 * PATM) Pp = 0.1 * PATM;
    const double d    = Pc - Pp;
    const bool   out  = d >= 0;
    const double Pu   = out ? Pc : Pp, Pd = out ? Pp : Pc, Tu = out ? Tc : Tp;
    const double rho  = Pu / (RGAS * Tu);
    // Volume change on the way through: the gas expands, and takes on the pipe's temperature.
    const double rat  = std::min(6.0, Pu / Pd) * (out ? Tp / Tc : 1.0);
    const double comp = GAM * Pc * DT / V;
    const double Zt   = out ? Z * rat + comp : Z + comp * rat;
    const double k    = 2 * A * A / rho;
    double U = 0.5 * (-k * Zt + std::sqrt(k * k * Zt * Zt + 4 * k * std::fabs(d)));
    U = std::min(U, 0.67 * A * std::sqrt(RGAS * Tu));               // choked at sonic speed
    if (!out) {                                                     // density at the actual port pressure
        Upipe = -U;
        return -U * std::max(0.1 * PATM, Pp - Z * U) / (RGAS * Tp);
    }
    Upipe = U * rat;
    return U * rho;
}

// =============================================================================
//  3. ENGINE DESCRIPTION
// =============================================================================

enum class Kind  { FourStroke, TwoStroke, Rotary };
enum class Blown { None, Turbo, Roots };
enum class Valve { None, BlowOff, Flutter };

struct CylSpec  { double fireDeg; int bank; double headerLen; int header; }; // header -1 = its own
struct PipeSpec { double len, dia, lossHz, gain; };                          // metres, metres, Hz, 0..1

// What the exhaust behind the engine does to the sound, above all on the overrun:
// how unburnt mixture lights up (or just puffs out), and how the pipe carries it.
enum class Exh { Default, Stock, Street, Turbo, Glasspack, Straight, OpenHeader, Expansion, Stack, OpenPipe };
struct ExhVoice {
    const char* name;
    double burnRate;     // chance per second that a pocket of mixture lights, relative
    double burnShare;    // how much of the pocket burns when it lights (little = it can pop again)
    double pocket;       // mixture left in the pipe before it has burnt or gone cold, relative
    double cool;         // how fast unburnt mixture stops being able to light, 1/s
    double amp;          // strength of each burn
    double tau;          // burn length, ms: short = sharp crack, long = dull thump
    double rise;         // attack, ms
    double lpHz;         // colour of the burn itself
    double hpHz;         // low cut on the burn (crackles are thin and sharp)
    double lateMul;      // late "crackle tune" burns inside the cylinder, relative
    double refl;         // open-end reflection at the tip (negative: inverted, as open pipes do)
    double tipHz;        // tip radiation low-pass
    double wallHz;       // pipe wall loss low-pass
    double muffHz, muffQ, muffDb;   // muffler absorption: a wide dip in the highs
    double packHz, packQ, packDb;   // glasspack / expansion chamber ring
    double bodyHz, bodyQ, bodyDb;   // boom of a big muffler or aircraft collector
    double level;        // overall exhaust level for this type
};
    static const ExhVoice& exhVoice(Exh e) {
    //                  name                            rate  share pocket cool  amp   tau   rise  lpHz   hpHz  late  refl   tipHz  wallHz  muffHz muffQ muffDb packHz packQ packDb bodyHz bodyQ bodyDb level
    static const ExhVoice v[] = {
        { "default", 1.00, 0.65, 1.00, 1.6, 1.00, 1.0, 0.12, 20000,   0, 1.0, -0.88,     0,     0,      0,  1,   0,     0,  1,   0,     0,  1,   0,  1.00 },
        { "stock silencers", 1.00, 0.65, 1.00, 1.6, 0.80, 3.4, 1.00,   480,   0, 1.0, -0.55,     0,     0,      0,  1,   0,     0,  1,   0,   120, 1.2,  7,  1.00 },
        { "street mufflers", 1.00, 0.65, 1.00, 1.6, 0.90, 2.8, 0.80,   650,   0, 1.0, -0.62,     0,     0,      0,  1,   0,     0,  1,   0,   150, 1.2,  6,  1.00 },
        { "turbo-back exhaust", 1.00, 0.65, 1.00, 1.6, 0.95, 0.8, 0.08,  9000, 500, 1.0, -0.70,     0,     0,      0,  1,   0,     0,  1,   0,     0,  1,   0,  1.00 },
        { "glasspack / race can", 1.00, 0.65, 1.00, 1.6, 1.00, 1.2, 0.14,  7000,   0, 1.0, -0.82,     0,     0,      0,  1,   0,     0,  1,   0,  1600, 2.0,  5,  1.00 },
        { "straight pipe", 1.00, 0.65, 1.00, 1.6, 1.20, 1.0, 0.09, 14000,  70, 1.0, -0.93,     0,     0,      0,  1,   0,     0,  1,   0,     0,  1,   0,  1.00 },
        { "open headers", 1.00, 0.65, 1.00, 1.6, 1.45, 1.3, 0.08, 16000,  45, 1.0, -0.95,     0,     0,      0,  1,   0,     0,  1,   0,     0,  1,   0,  1.00 },
        { "two-stroke expansion chamber", 1.00, 0.65, 1.00, 1.6, 0.85, 1.8, 0.30,  2600,   0, 1.0, -0.85,     0,     0,      0,  1,   0,     0,  1,   0,   260, 2.5,  5,  1.00 },
        { "aircraft stacks", 1.00, 0.65, 1.00, 1.6, 0.75, 3.2, 1.00,   420,   0, 1.0, -0.70,     0,     0,      0,  1,   0,     0,  1,   0,    85, 1.1,  5,  1.00 },
        { "short open pipe", 1.00, 0.65, 1.00, 1.6, 1.00, 1.0, 0.10, 12000,   0, 1.0, -0.90,     0,     0,      0,  1,   0,     0,  1,   0,     0,  1,   0,  1.00 },
    };
    return v[static_cast<int>(e)];
}
static const Exh kExhCycle[] = { Exh::Stock, Exh::Street, Exh::Turbo, Exh::Glasspack, Exh::Straight, Exh::OpenHeader, Exh::Expansion, Exh::Stack, Exh::OpenPipe };                          // metres, metres, Hz, 0..1

struct EngineSpec {
    std::string name, blurb;
    Kind   kind = Kind::FourStroke;
    bool   diesel = false;
    std::vector<CylSpec> cyl;

    double litres = 2, boreStroke = 1.0, compression = 10.5, rodRatio = 1.7;
    double idle = 850, redline = 6500, inertia = 0.12;
    double breath = 1.0;                         // valve area multiplier
    double evo = 128, evc = 374, ivo = 346, ivc = 588;   // valve timing, deg after firing TDC
    double friction = 1.0;
    double burnVar = 0.03;                       // how much each combustion differs
    double burnDur = 52;
    bool   flap = false;                         // the sound comes from a loose flap, see flapSound()
    bool   uniflow = false;                      // two-stroke: exhaust valves in the head (evo..evc), ports round the liner (ivo), blown airbox
    double airbox = 0;                           // uniflow: bar at redline from the gear-driven blower, before the exhaust carries the turbo
    bool   governed = false;                     // the pedal sets a speed and a governor finds the fuel for it

    double headerDia = 0.042;
    std::vector<PipeSpec> exhaust;               // per bank, collector to tip
    int    crossAfter = -1;                      // X-pipe after this exhaust section
    double crossMix = 0;
    double steep = 1.0;                          // exhaust rasp
    double exNoise = 1.0;                        // turbulence hiss
    double airHz = 11000;                        // distance to the listener dulls the exhaust

    double runnerLen = 0.32, plenum = 3.0;       // metres, litres
    double ductLen = 0.45;

    Blown  blown = Blown::None;
    double boostBar = 0, spool = 1.0, whistle = 1.0;
    Valve  bov = Valve::None;

    double crackle = 0.0;                        // pops on the overrun, 0..1
    Exh    exh = Exh::Default;                   // exhaust type; Default = the original exhaust behaviour
    double exLevel = 1, inLevel = 0.35, mechLevel = 0.18, gearWhine = 0;
    std::array<double, 3> block{{850, 1900, 3600}};      // structure resonances, Hz

    double mass = 1400, vmax = 260;              // vehicle
    int    gears = 6;
    double spread = 4.2, shiftTime = 0.22;       // first-to-top ratio spread; under 0.1 s = quick-shift
    double grip = 0.9;                           // tyre grip through the driven wheels, in g
    double squeal = 1.0;                         // tyre noise (0 on dirt)
    double pedalTime = 0.20;                     // seconds for the foot to push the gas right down
    bool   propeller = false;                    // propeller load instead of a car
    double propGear = 1.0; int propBlades = 3; double propLevel = 0.5;
};

// =============================================================================
//  4. THE ENGINE SIMULATION
// =============================================================================

struct Telemetry {
    double rpm = 0, throttle = 0, pedal = 0, brake = 0, clutch = 1, map = 1, boost = 0, kmh = 0, kw = 0, nm = 0, slip = 0, g = 0;
    int  gear = 0;
    bool running = false, limiter = false, shifting = false, clutchSlip = false, traction = false, launch = false;
    bool automatic = false, tcOn = true;
    bool absActive = false, handbrake = false;   // v3: ABS pulsing on the foot brake; e-brake held
    bool absDump = false;                        // v4: ABS is releasing the brake pressure right now
    bool absOn = true;                           // v4: ABS switched on (D-pad up toggles)
    double brakeApplied = 0, brakeLock = 1;      // brake pressure after ABS; pedal level where the tyres reach their limit
    bool hbLaunch = false;                       // automatic preloaded on the e-brake
    double distance = 0;                         // metres driven since the engine was created
    // For controller rumble
    bool cranking = false;
    double idleRpm = 850, redlineRpm = 6500, firesPerRev = 4;
    // Engine character for the controller rumble (see RumbleModel)
    double cycleDeg = 720, litres = 2, boostMax = 0, burnVar = 0.03;
    int    cylinders = 4;
    bool   diesel = false, turbo = false, roots = false, rotary = false, twoStroke = false, flap = false;
    double hTotRe[10]{}, hTotIm[10]{}, hBnkRe[10]{}, hBnkIm[10]{}, hHdrRe[10]{}, hHdrIm[10]{};
    int exhType = 0;                             // current exhaust type (Exh)
    int fiNow = 0;                               // parts build: 0 none, 1 turbo, 2 supercharger
    bool partsModified = false;                  // parts build: any part differs from stock
};


// =============================================================================
//  PARTS MENU (parts build): mix and match the parts the simulation models.
//  -1 = stock (whatever this engine came with).
// =============================================================================
struct Parts {
    int exh = -1;      // -1 stock, otherwise an Exh value (0 = the engine's original "default" exhaust behaviour)
    int fi = -1;       // -1 stock, 0 none, 1 turbo, 2 supercharger (Roots)
    int boost = -1;    // -1 stock, otherwise index into kBoostChoices
    int spool = -1;    // -1 stock, otherwise index into kSpoolChoices (turbo lag)
    int bov = -1;      // -1 stock, 0 none, 1 blow-off valve, 2 flutter (compressor surge)
    int wg = -1;       // wastegate sound: -1 stock (on for turbos), 0 off, 1 on
    int tyre = -1;     // tires: -1 stock, 0 drag slicks, 1 street, 2 race, 3 off-road
    int gbox = -1;     // gearbox: -1/0 stock, 1 two-stage race, 3..7 = that many speeds
    // v3: ratio edits. finalMul scales every gear (the sim has no separate final drive). gearMul scales one gear.
    double finalMul = 1.0;
    double gearMul[19] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    bool ratiosEdited() const { if (std::fabs(finalMul - 1) > 1e-9) return true; for (double m : gearMul) if (std::fabs(m - 1) > 1e-9) return true; return false; }
    void resetRatios() { finalMul = 1.0; for (double& m : gearMul) m = 1.0; }
    bool any() const { return exh >= 0 || fi >= 0 || boost >= 0 || spool >= 0 || bov >= 0 || wg >= 0 || tyre >= 0 || gbox > 0 || ratiosEdited(); }
    bool sameSetup(const Parts& o) const {
        if (!(exh == o.exh && fi == o.fi && boost == o.boost && spool == o.spool && bov == o.bov && wg == o.wg && tyre == o.tyre && gbox == o.gbox)) return false;
        if (std::fabs(finalMul - o.finalMul) > 1e-9) return false;
        for (int i = 0; i < 19; ++i) if (std::fabs(gearMul[i] - o.gearMul[i]) > 1e-9) return false;
        return true;
    }
    bool operator==(const Parts& o) const { return sameSetup(o); }
    bool operator!=(const Parts& o) const { return !(*this == o); }
};
static const double kBoostChoices[] = {0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 1.9};
static const int kNBoost = 7;
static const double kSpoolChoices[] = {0.6, 0.9, 1.2, 1.5, 1.9};
static const int kNSpool = 5;
// Exhaust choices in the menu: stock, then the engine's original behaviour, then every type M used to cycle through.
static const int kNExhChoices = 11;   // 0 stock, 1 default, 2..10 = kExhCycle[0..8]

// =============================================================================
//  v6: REAL VEHICLES. Each generic vehicle keeps its name and sound, with a real
//  vehicle's mass, drag, rolling resistance, gearing and peak torque underneath.
//  Data and sources: /workspace/fo-real/plan.md and vehicles.py.
//  realGear[] are gearbox ratios (overall ratios incl. primary and final for the bikes,
//  where fd = 1). Missing published ratios are estimated and flagged in realNote.
// =============================================================================
struct RealVehicle {
    bool real = false;                 // false: unchanged v5 physics (aircraft, Fart Engine, Grand Prix V10)
    const char* basedOn = "";
    double mass = 0;                   // kg, bikes include the rider
    double cda = 0;                    // Cd * frontal area (m^2)
    double crr = 0.012;
    double eta = 0.94;                 // drivetrain efficiency
    double kTq = 1.0;                  // torque calibration: real peak torque / simulated stock peak torque
    int n = 0;
    double gear[19] = {};
    double fd = 1, tyreR = 0.33;
    const char* note = "";
};
static RealVehicle realVehicle(const std::string& name) {
    RealVehicle v;
    auto set = [&](const char* based, double mass, double cda, double crr, double eta, double k, std::initializer_list<double> g, double fd, double r, const char* note) {
        v.real = true; v.basedOn = based; v.mass = mass; v.cda = cda; v.crr = crr; v.eta = eta; v.kTq = k;
        v.n = 0; for (double x : g) v.gear[v.n++] = x; v.fd = fd; v.tyreR = r; v.note = note;
    };
    if (name == "Muscle V8") set("2016 Camaro SS 6MT", 1671.5, 0.35 * 2.088203, 0.012, 0.88, 1.1548, {2.66, 1.78, 1.30, 1.00, 0.74, 0.50}, 3.73, 0.35025, "");
    else if (name == "Supercharged V8") set("2018 Challenger SRT Demon", 1941.4, 0.376 * 2.382874, 0.012, 0.85, 0.9783, {4.71, 3.14, 2.10, 1.67, 1.29, 1.00, 0.84, 0.67}, 3.09, 0.3451955, "");
    else if (name == "Flat-plane V8") set("Ferrari 458 Italia", 1565, 0.33 * 1.917258, 0.012, 0.90, 1.3993, {3.08, 2.18, 1.63, 1.29, 1.03, 0.84, 0.69}, 5.14, 0.35725, "tyre 295/35ZR20");
    else if (name == "Exotic V10") set("Huracan LP 610-4", 1553, 0.39 * 1.829031, 0.012, 0.85, 1.1544, {3.133, 2.083, 1.513, 1.140, 0.898, 0.711, 0.525}, 3.588, 0.3455, "DL800 ratios from the R8; FD estimated 3.588 for all gears");
    else if (name == "Grand Tourer V12") set("Ferrari 812 Superfast", 1744, 0.33 * 2.052237, 0.012, 0.90, 1.2225, {3.08, 2.18, 1.63, 1.29, 1.03, 0.84, 0.69}, 5.14, 0.36425, "ratios not published; 458's 7DCT ratios used (estimated)");
    else if (name == "Air-cooled Flat-six") set("1994 Porsche 911 Carrera (993)", 1370, 0.33 * 1.84, 0.012, 0.88, 1.0649, {3.82, 2.15, 1.56, 1.24, 1.02, 0.82}, 3.44, 0.31345, "");
    else if (name == "Turbo Straight-six") set("Toyota GR Supra 3.0 6MT", 1502, 0.32 * 1.954620, 0.012, 0.88, 0.7457, {4.110, 2.315, 1.542, 1.179, 1.000, 0.846}, 3.460, 0.33755, "");
    else if (name == "Rally Five-cylinder") set("Audi Sport quattro (road)", 1270, 0.40 * 1.968192, 0.013, 0.85, 0.6880, {3.50, 2.12, 1.43, 1.03, 0.76}, 3.88, 0.29625, "only top 0.76 and FD 3.88 published; 1st-4th estimated");
    else if (name == "Hot Hatch Four") set("Honda Civic Type R (EP3)", 1190, 0.34 * 1.977862, 0.012, 0.90, 1.1323, {3.266, 2.130, 1.517, 1.212, 0.972, 0.780}, 4.764, 0.30815, "");
    else if (name == "Boxer Four Turbo") set("2015 Subaru WRX STI", 1535.9, 0.34 * 2.162485, 0.012, 0.85, 0.8512, {3.636, 2.235, 1.521, 1.137, 0.971, 0.756}, 3.90, 0.3266, "");
    else if (name == "Twin-rotor Rotary") set("Mazda RX-8 6MT", 1389, 0.30 * 1.938, 0.012, 0.88, 1.1931, {3.760, 2.269, 1.645, 1.187, 1.000, 0.843}, 4.444, 0.32985, "tyre 225/45R18");
    else if (name == "Cruiser V-twin") set("Harley Road King M8 107 + rider", 457, 0.65, 0.015, 0.90, 0.9315, {9.593, 6.65, 4.938, 4.00, 3.407, 2.875}, 1.0, 0.3276, "");
    else if (name == "Superbike Four") set("BMW S 1000 RR (2019) + rider", 272, 0.30, 0.015, 0.92, 1.4791, {11.5749, 9.1436, 7.5519, 6.5593, 5.9471, 5.5142}, 1.0, 0.3204, "");
    else if (name == "Two-stroke Dirt Bike") set("KTM 200 XC-W + rider", 175, 0.60, 0.020, 0.92, 2.5066, {27.619, 22.486, 17.921, 14.889, 12.953, 10.881}, 1.0, 0.3366, "primary 23/73, gears 13:33 15:31 17:28 19:26 21:25 20:20, secondary 14:48; rear 120/90-18");
    // Locomotives drive through a generator and motors; a few notional gears stand in for that here. The gears, drag and
    // vehicles below are estimates, and torque is calibrated to about 2,460, 3,280 and 560 kW at full speed.
    else if (name == "EMD 645 Diesel") set("four-axle diesel-electric locomotive", 118000, 11, 0.002, 0.85, 0.88, {6.80, 4.60, 3.20, 2.20, 1.50, 1.05}, 1.0, 0.508, "estimated");
    else if (name == "Cummins QSK95 Diesel") set("four-axle passenger locomotive", 125000, 9, 0.002, 0.85, 0.79, {10.0, 6.90, 4.80, 3.40, 2.42, 1.72}, 1.0, 0.508, "estimated");
    else if (name == "Cummins KTA19 Diesel") set("40 t hauler", 40000, 12, 0.020, 0.85, 0.98, {6.50, 4.50, 3.10, 2.12, 1.46, 1.00}, 7.8, 0.80, "estimated");
    else if (name == "Semi-truck Diesel") set("Freightliner Cascadia DD13 at 17 t", 17000, 0.60 * 10.66, 0.0065, 0.85, 0.9114, {14.40, 12.29, 8.56, 7.30, 6.05, 5.16, 4.38, 3.74, 3.20, 2.73, 2.29, 1.95, 1.62, 1.38, 1.17, 1.00, 0.86, 0.73}, 3.08, 0.507, "18-speed RTLO-16918B, axle 3.08 assumed");
    if (name == "Twin-rotor Rotary") v.cda = 0.30 * (0.816 * 69.7 * 0.0254 * 52.8 * 0.0254);
    return v;
}

// v6: drag-racing transmissions that replace the old generic "2-stage race" gearbox.
// conv: 0 clutch, 1 torque converter, 2 torque converter with lockup.
struct DragBox { int code; int gears; double r[5]; int conv; double shiftTime; bool dog; const char* name; const char* shortName; };
static const DragBox kDragBoxes[] = {
    { 1, 2, {1.76, 1.00},                       1, 0.30,  false, "GM Powerglide 2-speed automatic (1.76, 1.00), torque converter", "Powerglide"},
    {20, 2, {1.45, 1.00},                       1, 0.12,  false, "Lencodrive 2-speed automatic (1.45, 1.00), torque converter", "Lencodrive"},
    {21, 3, {1.7947, 1.31, 1.00},               0, 0.035, true,  "Stacked Lenco 3-speed (1.79, 1.31, 1.00), clutch, full-throttle shifts", "Lenco 3-spd"},
    {22, 4, {2.4589, 1.7947, 1.31, 1.00},       0, 0.035, true,  "Stacked Lenco 4-speed (2.46, 1.80, 1.31, 1.00), clutch, full-throttle shifts", "Lenco 4-spd"},
    {23, 5, {3.6146, 2.4589, 1.7947, 1.31, 1.00}, 0, 0.035, true, "Stacked Lenco 5-speed (3.61, 2.46, 1.80, 1.31, 1.00), clutch, full-throttle shifts", "Lenco 5-spd"},
    {24, 4, {2.4589, 1.7947, 1.31, 1.00},       1, 0.035, true,  "Bruno converter drive + Lenco 4-speed (2.46, 1.80, 1.31, 1.00)", "Bruno+Lenco 4"},
    {25, 2, {1.45, 1.00},                       0, 0.040, true,  "B&J 2-speed planetary (1.45, 1.00), clutch", "B&J 2-speed"},
    {26, 3, {2.48, 1.48, 1.00},                 2, 0.30,  false, "Billet TH400 3-speed (2.48, 1.48, 1.00), lockup converter", "TH400 lockup"},
    {27, 2, {1.48, 1.00},                       2, 0.30,  false, "TH400 custom 2-speed (1.48, 1.00), lockup converter", "TH400 2-speed"},
};
static const DragBox* dragBoxFor(int code) { for (const DragBox& b : kDragBoxes) if (b.code == code) return &b; return nullptr; }
// Gearbox menu order: stock, the drag boxes, then 3..7, 10 and 16 speeds.
static const int kGboxOrder[] = {0, 1, 20, 21, 22, 23, 24, 25, 26, 27, 3, 4, 5, 6, 7, 10, 16};
static const int kNGboxOrder = 17;
static int gboxIndex(int code) { for (int i = 0; i < kNGboxOrder; ++i) if (kGboxOrder[i] == code || (i == 0 && code < 0)) return i; return 0; }
static int gboxGearCount(int code, int stockGears) {
    if (const DragBox* b = dragBoxFor(code)) return b->gears;
    if ((code >= 3 && code <= 7) || code == 10 || code == 16) return code;
    return stockGears;
}
static std::string gboxShort(int code) {
    if (const DragBox* b = dragBoxFor(code)) return b->shortName;
    if ((code >= 3 && code <= 7) || code == 10 || code == 16) return std::to_string(code) + "-speed";
    return "stock";
}

class Engine {
public:
    EngineSpec spec;
    EngineSpec stock;                            // the engine as it came, before any parts

    explicit Engine(const EngineSpec& s, bool calibrate = true) : spec(s), stock(s) {
        build();
        if (calibrate) calibrateLevels();
    }

    // ---- controls ------------------------------------------------------------
    // The pedals are targets: a foot needs a moment to travel, see pedals().
    void setThrottle(double t) { gasTarget = clampd(t, 0, 1); }
    void setBrake(double b)    { brakeTarget = clampd(b, 0, 1); }
    void setClutch(double c)   { clutchTarget = clampd(c, 0, 1); }              // 1 = pedal pushed down
    void setAutomatic(bool on) { automatic = on && !spec.propeller; }
    void setTraction(bool on)  { tcOn = on; }
    void setHandbrake(bool on) { handbrakeOn = on && !spec.propeller; }   // e-brake: locks the driven wheels, no ABS
    void setAbs(bool on)       { absOn = on; }
    void toggleIgnition()      { if (ignition) ignition = false; else start(); }
    void start()               { ignition = true; starter = 5.0; catchT = 0.45 + 0.5 * rng.uni(); }
    void warmStart()           { ignition = true; catchT = 0; omega = spec.idle * 2 * PI / 60; }

    enum class Shift { Ok, AtEnd, TooFast };
    Shift shift(int dir) {
        if (spec.propeller) return Shift::AtEnd;
        const int from = shifting ? shiftTo : gear;
        int to = std::max(0, std::min(spec.gears, from + dir));
        if (to == from) return Shift::AtEnd;
        // From neutral while rolling, pick the gear that suits the speed.
        if (from == 0) while (to < spec.gears && gearRpm(to) > spec.redline * 0.85) ++to;
        if (dir < 0 && to > 0 && gearRpm(to) > spec.redline * 1.02) return Shift::TooFast;   // would over-rev
        if (shifting && swapped) { queued = dir; return Shift::Ok; }                       // finish this one first
        if (shifting) { shiftTo = to; return Shift::Ok; }
        beginShift(to);
        return Shift::Ok;
    }
    Shift userShift(int dir) { userHold = 2.5; return shift(dir); }     // the automatic leaves the driver's choice alone for a bit
    void neutral() { if (gear || shifting) { queued = 0; beginShift(0); } }
    double gearRpm(int g) const { return wheel * ratio(g) * 60 / (2 * PI); }              // rpm the wheels would ask for

    // Firing-pattern harmonics over one engine cycle, for the controller rumble beat.
    void rumbleCharacter(Telemetry& t) const {
        const int n = std::max(1, static_cast<int>(spec.cyl.size()));
        t.cycleDeg = cycle; t.cylinders = n; t.litres = spec.litres;
        t.boostMax = spec.boostBar; t.burnVar = spec.burnVar;
        t.diesel = spec.diesel; t.turbo = spec.blown == Blown::Turbo; t.roots = spec.blown == Blown::Roots;
        t.rotary = spec.kind == Kind::Rotary; t.twoStroke = spec.kind == Kind::TwoStroke; t.flap = spec.flap;
        const int bank0 = spec.cyl.empty() ? 0 : spec.cyl[0].bank;
        double hMean = 0;
        for (const CylSpec& c : spec.cyl) hMean += c.headerLen;
        hMean /= n;
        std::vector<int> seen;
        for (const CylSpec& c : spec.cyl) if (std::find(seen.begin(), seen.end(), c.bank) == seen.end()) seen.push_back(c.bank);
        const bool twoBanks = seen.size() == 2;
        for (int k = 1; k <= 10; ++k) {
            double tr = 0, ti = 0, br = 0, bi = 0, hr = 0, hi = 0;
            for (const CylSpec& c : spec.cyl) {
                const double a = 2 * PI * k * c.fireDeg / cycle, cs = std::cos(a), sn = -std::sin(a);
                tr += cs; ti += sn;
                if (twoBanks) { const double w = c.bank == bank0 ? 1.0 : -1.0; br += w * cs; bi += w * sn; }
                const double hw = hMean > 1e-6 ? (c.headerLen - hMean) / hMean : 0.0;
                hr += hw * cs; hi += hw * sn;
            }
            t.hTotRe[k - 1] = tr / n; t.hTotIm[k - 1] = ti / n;
            t.hBnkRe[k - 1] = br / n; t.hBnkIm[k - 1] = bi / n;
            t.hHdrRe[k - 1] = hr / n; t.hHdrIm[k - 1] = hi / n;
        }
    }

    Telemetry telemetry() const {
        Telemetry t;
        t.rpm = rpm(); t.throttle = thr; t.pedal = pedal; t.brake = brake; t.clutch = 1 - clutchPedal;
        t.map = pPlenum / PATM; t.boost = boost / 1e5;
        t.exhType = static_cast<int>(exhNow);
        t.fiNow = spec.blown == Blown::None ? 0 : spec.blown == Blown::Turbo ? 1 : 2;
        t.partsModified = fitted.any();
        t.kmh = vel * 3.6; t.nm = showT; t.kw = std::max(0.0, showT * omega / 1000);
        t.gear = shifting && swapped ? shiftTo : gear;
        t.running = ignition && rpm() > spec.idle * 0.5; t.limiter = limiting;
        t.shifting = shifting; t.clutchSlip = gear > 0 && !shifting && !locked && pedal > 0.03 && ignition;
        t.slip = slip; t.g = accel / 9.81; t.traction = tcCut > 0.08; t.launch = launchHold; t.automatic = automatic; t.tcOn = tcOn;
        t.hbLaunch = hbLaunch; t.distance = dist;
        t.cranking = ignition && (starter > 0 || catchT > 0) && !t.running;
        t.absActive = absActive; t.handbrake = hand > 0.05;
        t.absDump = absActive && absDump; t.absOn = absOn;
        t.brakeApplied = brakeApplied;
        t.brakeLock = 9.81 * spec.grip / std::max(std::min(9.0, spec.grip * 10.5), 1.20 * 9.81 * spec.grip);
        t.idleRpm = spec.idle; t.redlineRpm = spec.redline;
        t.firesPerRev = spec.cyl.size() * 360.0 / cycle;
        rumbleCharacter(t);
        return t;
    }
    double rpm() const { return omega * 60 / (2 * PI); }
    // v3 dyno: hold the engine at a set speed on a virtual brake, full throttle.
    void dynoBegin() { ignition = true; catchT = 0; starter = 0; holdRpm = true; gear = 0; shifting = false; gasTarget = pedal = 1; }
    void dynoRpm(double r) { omega = r * 2 * PI / 60; }
    double dynoTorque() const { return showT; }
    double gearRatio(int g) const { return ratio(g); }

    double road = 0;             // tyres and wind, a fifth microphone signal written by step()

    // One simulation step. Fills the exhaust (stereo), intake and mechanical signals.
    void step(double& exL, double& exR, double& in, double& mech) {
        pedals();
        gearbox();
        controls();
        const double dTheta = omega * DT;                               // crank radians this step
        thetaDeg += dTheta * (180 / PI);
        if (thetaDeg >= cycle) thetaDeg -= cycle;

        const double gasSpeed = 0.86 + 0.18 * heat;
        for (auto& h : headers) { h.pipe.arrive(gasSpeed); h.U = 0; }
        for (auto& b : banks) for (auto& p : b.pipes) p.arrive(gasSpeed);

        double torque = 0, knock = 0, runnerFlow = 0;
        for (auto& c : cyls) {
            if (spec.uniflow)                 stepUniflow(c, dTheta, torque, knock, runnerFlow);
            else if (spec.kind == Kind::TwoStroke) stepTwoStroke(c, dTheta, torque, knock, runnerFlow);
            else                              stepFourStroke(c, dTheta, torque, knock, runnerFlow);
        }

        stepIntake(runnerFlow, in);
        stepExhaust(exL, exR);
        if (spec.flap) exL = exR = flapSound();
        stepCrank(torque);
        stepMechanical(knock, mech);
        road = roadSound();

        exL *= gEx * spec.exLevel; exR *= gEx * spec.exLevel;
        in = in * gIn * spec.inLevel + blowerSound();
        if (spec.propeller) { double p = propSound(); exL += p; exR += p; }
    }

private:
    struct Cylinder {
        CylSpec s{};
        int header = 0;
        double V = 0, P = PATM, T = 400, m = 0, mf = 0;   // volume, pressure, temp, mass, fresh mass
        double back = 0;                                   // burnt gas pushed back into the intake
        double Q = 0, xb = 0, burnStart = 0, burnDur = 50; // heat release
        bool   armed = true, burning = false;
        double Ux = 0;                                     // last exhaust flow
        double trim = 1;                                   // each cylinder is a little different
        double Pcc = PATM;                                 // crankcase pressure (two-stroke)
        double lastPh = 0;
        Pipe   runner;
    };
    struct Header { Pipe pipe; int bank = 0; double U = 0, Ulast = 0; };
    struct Bank {
        std::vector<Pipe> pipes;
        std::vector<int>  heads;
        OnePole tip, n1, n2, air;
        double fuel = 0, popEnv = 0, popTail = 0, popAmp = 0, popRise = 0, popTau = 0.002, panL = 0.7, panR = 0.7;
        double pj = 0, fIn = 0;
        OnePole popLp, popHp;                      // colour of the overrun burns for this exhaust
        OnePole stLp1, stLp2;                      // parts build: steady-tone muffling of a changed exhaust type
        Biquad stBody, stPack;                     // parts build: boom / resonance of a changed exhaust type
        Biquad popBody;                            // boom a muffler or chamber gives each burn
        Biquad muff, pack, body;                   // muffler absorption, packing/chamber ring, boom
        double popped = 0;                         // debug: overrun burns so far
    };
    Exh exhNow = Exh::Default;
    Exh stockExh = Exh::Default;
    bool steadyVoiced = false;                   // parts build: a non-stock exhaust type colours the steady exhaust tone
    Parts fitted;
    ExhVoice ev = exhVoice(Exh::Default);

    std::vector<Cylinder> cyls;
    std::vector<Header>   headers;
    std::vector<Bank>     banks;
    Pipe duct;
    OnePole ductTip, inNoise;
    Rng rng;

    double cycle = 720, norm = 1;             // shaft degrees per cycle; scale to 4-stroke degrees
    double Vd = 0, Vc = 0, crankR = 0, rodL = 0, pistonA = 0;
    double Aex = 0, Ain = 0, Athr = 0, Vpl = 0;

    double omega = 0, thetaDeg = 0;
    double pedal = 0, thr = 0, thrLP = 0, idleTrim = 0.02, idleAir = 0, idleSpark = 1, govTrim = 0.1, rateLP = 0, lastRpm = 0, brake = 0;
    double gasTarget = 0, brakeTarget = 0, clutchTarget = 0, clutchPedal = 0, want = 0, alpha = 0, lastOmega = 0;
    double pPlenum = PATM, boost = 0, turbo = 0, exFlow = 0, exFlowRef = 1, throttleFlow = 0;
    double heat = 0.4, torqueLP = 0, peakTorque = 100;
    bool   ignition = false;
    double catchT = 0, starter = 0, fuelCut = 0, limitHold = 0;
    bool   limiting = false, overrun = false, cutSpark = false;
    bool   holdRpm = false;
    // gearbox and clutch
    int    gear = 0, shiftFrom = 0, shiftTo = 0, queued = 0;
    bool   shifting = false, swapped = false, quick = false, locked = false, automatic = false, launchHold = false;
    bool   hbLaunch = false;                     // automatic held at a stop by the e-brake, clutch open
    bool   handbrakeOn = false, absOn = true, absActive = false, absReleased = false;
    bool absDump = false; double brakeApplied = 0; int absCycles = 0;
    double hand = 0, absTimer = 0, absPhase = 0;
    double shiftT = 0, bite = 1, twist = 0, shaftT = 0, autoWait = 0, userHold = 0, matchedT = 0;
    // car
    double vel = 0, accel = 0, wheel = 0, slip = 0, tyreF = 0, gTop = 1, tcCut = 0, tcHeld = 0, showT = 0;
    double dist = 0;
    bool   tcOn = true;
    double bovPhase = 0, bovT = 0, bovAmp = 0, lastThr = 0;
    // parts v2: wastegate
    bool wgOn = true;
    bool dirtTyres = false;
    bool twoStage = false;
    int boxStyle = 0;
    // v6: real vehicle data and drag transmissions
    RealVehicle rv;
    const DragBox* dbox = nullptr;
    bool convOn = false, convLockup = false, convLocked = false, noLift = false, dogBox = false;
    double driveOut = 0;             // torque (crank Nm) leaving the clutch or converter toward the gearbox
    double convC = 1;                // converter capacity: pump torque = convC * we * (we - wt) while driving
    double etaNow = 0.94;
    double finalMul = 1.0, gearMul[19] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    Biquad dirtBp;
    double wgThr = 0, wgThrSlow = 0, wgVent = 0, wgHold = 0, wgChatPh = 0, wgChatRate = 40, wgCool = 0, wgRel = 0;
    double spoolWh = 0;
    Biquad wgBp1, wgBp2, wgMetal;
    double phTurbo = 0, phBlower = 0, phGear = 0, phStart = 0, phProp = 0;
    double phMesh = 0, meshEnv = 0, phLobe = 0;
    Rng scNoise{0x5bd1e995u};                       // own noise stream, so the engine's randomness (and rumble timing) is unchanged
    Biquad scR1, scR2, scR3, scAir;
    OnePole scLp;
    OnePole bovLp, bovHp, propLp, propHp, whLp, roadLp, windLp, windHp, scrubLp;
    Biquad sq1, sq2, sc1, sc2;
    double scEnv = 0, scPh = 0;
    Biquad ch1, ch2;                             // v4: ABS tire chirp
    double chEnv = 0, chPh = 0, chT = 0; bool absDumpWas = false;
    double sqEnv = 0, clunk = 0;
    double wob = 0;

    // loose flap
    double push = 0, gut = 0, tank = 1, flapX = -1, flapV = 0, flowWas = 0, leak = 0, grip = 1;
    OnePole sway, soft, wet;
    Biquad cheeks;

    Biquad res[3];
    double tick = 0; OnePole tickLp, knockHp, mechLp;

    double gEx = 1, gIn = 1, gMech = 1;

    // ---- exhaust type ----------------------------------------------------------
    static void peakEq(Biquad& q, double f, double Q, double dB) {
        const double A = std::pow(10, dB / 40), w = 2 * PI * f / SR, al = std::sin(w) / (2 * Q), c = std::cos(w);
        const double a0 = 1 + al / A;
        q.b0 = (1 + al * A) / a0; q.b1 = -2 * c / a0; q.b2 = (1 - al * A) / a0; q.a1 = -2 * c / a0; q.a2 = (1 - al / A) / a0;
    }
    void setupExhaustVoice(Bank& bk) {
        bk.popLp.set(ev.lpHz); bk.popHp.set(ev.hpHz);
        if (ev.bodyHz > 0 && ev.bodyDb != 0) peakEq(bk.popBody, ev.bodyHz, ev.bodyQ, ev.bodyDb); else bk.popBody = Biquad{};
        if (ev.muffHz > 0) peakEq(bk.muff, ev.muffHz, ev.muffQ, ev.muffDb); else bk.muff = Biquad{};
        if (ev.packHz > 0) peakEq(bk.pack, ev.packHz, ev.packQ, ev.packDb); else bk.pack = Biquad{};
        if (ev.bodyHz > 0) peakEq(bk.body, ev.bodyHz, ev.bodyQ, ev.bodyDb); else bk.body = Biquad{};
        if (ev.tipHz > 0) bk.tip.set(std::min(bk.tip.a > 0 ? 1e9 : 1e9, ev.tipHz));
    }
    // Tip radiation cutoff as the pipes alone would set it (needed when switching types live).
    double baseTipHz = 0;

public:
    Exh exhaustType() const { return exhNow; }
    const char* exhaustName() const { return ev.name; }
    void setExhaust(Exh e) {
        exhNow = e; ev = exhVoice(e);
        for (auto& bk : banks) {
            setupExhaustVoice(bk);
            const double rTip = spec.exhaust.back().dia / 2;
            bk.tip.set(clampd(0.18 * 575.0 / rTip, 800, 9000));
            for (auto& p : bk.pipes) if (ev.wallHz > 0) { p.lossF.set(ev.wallHz); p.lossB.set(ev.wallHz); }
        }
        if (ev.wallHz <= 0) {   // back to the pipe specs' own losses: rebuild those filters
            for (auto& bk : banks) for (size_t k = 0; k < bk.pipes.size(); ++k) { bk.pipes[k].lossF.set(spec.exhaust[k].lossHz); bk.pipes[k].lossB.set(spec.exhaust[k].lossHz); }
        }
        // Parts build: the engine's own exhaust keeps v4's steady tone exactly. Any other type now also
        // changes the steady exhaust: tip reflection, muffling, boom and resonance (see stepExhaust).
        steadyVoiced = exhNow != stockExh && exhNow != Exh::Default;
        for (auto& bk : banks) {
            bk.stLp1.set(std::min(ev.lpHz * 1.6, 20000.0)); bk.stLp2.set(std::min(ev.lpHz * 1.6, 20000.0));
            if (ev.bodyHz > 0) peakEq(bk.stBody, ev.bodyHz, ev.bodyQ, ev.bodyDb * 0.8); else bk.stBody = Biquad{};
            if (ev.packHz > 0) peakEq(bk.stPack, ev.packHz, ev.packQ, ev.packDb * 1.2); else bk.stPack = Biquad{};
        }
    }
    // Parts menu: change the fitted parts on the running engine, no restart.
    void applyParts(const Parts& p) {
        // Exhaust
        if (p.exh < 0) { if (exhNow != stockExh) setExhaust(stockExh); }
        else setExhaust(static_cast<Exh>(std::min(p.exh, 9)));
        // Forced induction
        const Blown wasBlown = spec.blown;
        spec.blown = p.fi < 0 ? stock.blown : p.fi == 0 ? Blown::None : p.fi == 1 ? Blown::Turbo : Blown::Roots;
        spec.boostBar = stock.boostBar; spec.spool = stock.spool; spec.bov = stock.bov; spec.whistle = stock.whistle;
        if (p.fi >= 0 && spec.blown != stock.blown && spec.blown != Blown::None) {
            // A part this engine never had: give it typical values from the engines that do have it.
            if (spec.blown == Blown::Turbo) {
                if (stock.blown != Blown::Turbo) { spec.boostBar = 1.2; spec.spool = 1.2; spec.bov = Valve::BlowOff; spec.whistle = 1.2; }
            } else {
                if (stock.blown != Blown::Roots) { spec.boostBar = 0.8; spec.whistle = 1.3; spec.bov = Valve::None; }
            }
        }
        if (p.boost >= 0) spec.boostBar = kBoostChoices[std::min(p.boost, kNBoost - 1)];
        if (p.spool >= 0) spec.spool = kSpoolChoices[std::min(p.spool, kNSpool - 1)];
        if (p.bov >= 0) spec.bov = p.bov == 0 ? Valve::None : p.bov == 1 ? Valve::BlowOff : Valve::Flutter;
        wgOn = p.wg < 0 ? true : p.wg == 1;
        // Tires. Aircraft ignore them.
        spec.grip = stock.grip; spec.squeal = stock.squeal; dirtTyres = false;
        // Gearbox: two-stage race gearbox, two forward gears (low, high), quick dog shift.
        spec.gears = stock.gears; spec.spread = stock.spread; spec.shiftTime = stock.shiftTime; twoStage = false;
        dbox = stock.propeller ? nullptr : dragBoxFor(p.gbox);
        convOn = dbox && dbox->conv > 0; convLockup = dbox && dbox->conv == 2; convLocked = false;
        noLift = dbox && dbox->dog && dbox->shiftTime < 0.1; dogBox = dbox && dbox->dog;
        if (dbox) {
            spec.gears = dbox->gears; spec.shiftTime = dbox->shiftTime; twoStage = dbox->dog;
        } else if (p.gbox >= 3 && p.gbox <= 7 && !stock.propeller) {
            // v3: n-speed gearbox. Keeps the vehicle's first-to-top spread; more gears = closer ratios.
            spec.gears = p.gbox;
        } else if ((p.gbox == 10 || p.gbox == 16) && !stock.propeller) {
            spec.gears = p.gbox;                       // v4: 10-speed Ford-style, 16-speed 18-wheeler style
        }
        boxStyle = (!stock.propeller && (p.gbox == 10 || p.gbox == 16)) ? p.gbox : 0;
        if (!stock.propeller) {
            if (gear > spec.gears) gear = spec.gears;
            if (shifting && shiftTo > spec.gears) shiftTo = spec.gears;
        }
        finalMul = p.finalMul;
        for (int i = 0; i < 19; ++i) gearMul[i] = p.gearMul[i];
        if (p.tyre >= 0 && !stock.propeller) {
            switch (p.tyre) {
                case 0: spec.grip = 1.45; spec.squeal = 1.2; break;                         // drag slicks
                case 1: spec.grip = 0.90; spec.squeal = 0.9; break;                         // street tires
                case 2: spec.grip = 1.25; spec.squeal = 1.1; break;                         // race tires
                default: spec.grip = stock.squeal == 0 ? std::min(stock.grip, 0.60) : 0.60; spec.squeal = 0; dirtTyres = true; break;   // off-road
            }
        }
        if (spec.blown == Blown::None) spec.boostBar = 0;
        if (spec.blown != wasBlown) { turbo = 0; bovT = 0; bovAmp = 0; lastThr = thrLP; }
        if (spec.blown == Blown::None) { boost = 0; turbo = 0; }
        else if (spec.blown == Blown::Turbo) boost = spec.boostBar * 1e5 * turbo * turbo;
        const double perCycle = spec.kind == Kind::TwoStroke ? 2 : 1;
        const double shownL = spec.litres * (spec.kind == Kind::Rotary ? 2 : 1);
        peakTorque = 95 * shownL * perCycle * (1 + 0.8 * spec.boostBar);
        if (rv.real) peakTorque *= rv.kTq;          // v6: clutch, starter and handbrake capacity follow the calibrated torque
        fitted = p;
    }
    const Parts& fittedParts() const { return fitted; }
    Exh stockExhaust() const { return stockExh; }
    void cycleExhaust() { 
        int i = 0; const int n = static_cast<int>(sizeof kExhCycle / sizeof kExhCycle[0]);
        for (int k = 0; k < n; ++k) if (kExhCycle[k] == exhNow) i = k + 1;
        setExhaust(kExhCycle[i % n]);
    }
private:

    // ---- construction --------------------------------------------------------
    void build() {
        exhNow = spec.exh;
        if (const char* fe = std::getenv("FO_EXHAUST")) { const int k = std::atoi(fe); if (k >= 0 && k <= 9) exhNow = static_cast<Exh>(k); }
        stockExh = exhNow;
        ev = exhVoice(exhNow);
        const int n = static_cast<int>(spec.cyl.size());
        cycle = spec.kind == Kind::Rotary ? 1080 : (spec.kind == Kind::TwoStroke ? 360 : 720);
        norm  = spec.kind == Kind::Rotary ? 720.0 / 1080.0 : 1.0;
        Vd = spec.litres * 1e-3 / n;
        if (spec.kind == Kind::Rotary) Vd = spec.litres * 1e-3 / (n / 3.0);     // three faces per rotor
        Vc = Vd / (spec.compression - 1);
        const double bore = std::cbrt(4 * Vd * spec.boreStroke / PI);
        pistonA = PI * bore * bore / 4;
        crankR = Vd / pistonA / 2;
        rodL = crankR * 2 * spec.rodRatio;
        Aex = 0.120 * pistonA * spec.breath;
        Ain = 0.155 * pistonA * spec.breath;
        const int breathers = spec.kind == Kind::Rotary ? n / 3 : n;
        // Few cylinders share a throttle poorly (their intake strokes do not overlap), so it must be larger.
        Athr = 0.085 * pistonA * breathers * spec.breath * std::pow(std::max(1.0, 4.0 / breathers), 0.7);
        if (spec.kind == Kind::TwoStroke) Athr *= 1.4;
        Vpl = spec.plenum * 1e-3;

        const double cEx = 575, rhoEx = 0.40, cIn = 345, rhoIn = 1.19;

        int nb = 0;
        for (auto& c : spec.cyl) nb = std::max(nb, c.bank + 1);
        banks.resize(nb);
        const double Sh = PI * spec.headerDia * spec.headerDia / 4;

        cyls.resize(n);
        for (int i = 0; i < n; ++i) {
            Cylinder& c = cyls[i];
            c.s = spec.cyl[i];
            c.trim = 1 + 0.012 * rng.bi();
            c.V = volume(0); c.m = PATM * c.V / (RGAS * 400);
            const double Sr = 0.28 * pistonA * spec.breath;
            c.runner.init(spec.runnerLen * (1 + 0.008 * rng.bi()), Sr, cIn, rhoIn, 6500, 1.0, 0);   // no broadband loss: it would act as an air leak
            int h = c.s.header;
            if (h < 0) h = static_cast<int>(headers.size());
            if (h >= static_cast<int>(headers.size())) {
                headers.resize(h + 1);
                headers[h].bank = c.s.bank;
                headers[h].pipe.init(c.s.headerLen * (1 + 0.004 * rng.bi()), Sh, cEx * 1.06, rhoEx, 14000, 0.985, spec.steep);
                banks[c.s.bank].heads.push_back(h);
            }
            c.header = h;
        }
        for (int b = 0; b < nb; ++b) {
            Bank& bk = banks[b];
            for (auto& p : spec.exhaust) {
                bk.pipes.emplace_back();
                // small left/right length differences keep the two tips from sounding cloned
                bk.pipes.back().init(p.len * (1 + 0.035 * b / std::max(1, nb)), PI * p.dia * p.dia / 4,
                                     cEx * 0.95, rhoEx, p.lossHz, p.gain, spec.steep);
            }
            const double rTip = spec.exhaust.back().dia / 2;
            bk.tip.set(clampd(0.18 * cEx / rTip, 800, 9000));
            bk.n1.set(3200); bk.n2.set(260); bk.air.set(spec.airHz);
            setupExhaustVoice(bk);
            const double pan = nb == 1 ? 0 : (2.0 * b / (nb - 1) - 1) * 0.55;
            bk.panL = std::cos((pan + 1) * PI / 4); bk.panR = std::sin((pan + 1) * PI / 4);
        }

        duct.init(spec.ductLen, Athr * 1.7, cIn, rhoIn, 7000, 0.97, 0);
        ductTip.set(clampd(0.18 * cIn / std::sqrt(Athr * 1.7 / PI), 500, 6000));
        inNoise.set(3500);

        for (int i = 0; i < 3; ++i) res[i].bandpass(spec.block[i], i == 0 ? 2.2 : 3.0, SR);
        tickLp.set(5500); knockHp.set(700); mechLp.set(9000);
        kOpen = lpCoef(25); kClose = lpCoef(spec.shiftTime < 0.1 ? 18 : 11);
        bovLp.set(5200); bovHp.set(900);
        wgBp1.bandpass(1500, 1.1, SR); wgBp2.bandpass(3100, 1.6, SR); wgMetal.bandpass(2350, 9, SR);
        // Supercharger case and inlet resonances that turn gear mesh into a whine
        scR1.bandpass(2100, 2.6, SR); scR2.bandpass(3300, 3.2, SR); scR3.bandpass(4700, 3.6, SR); scAir.bandpass(3800, 0.8, SR); scLp.set(1400); propLp.set(700); propHp.set(60); whLp.set(9000);
        roadLp.set(260); windLp.set(900); windHp.set(250); scrubLp.set(2600);
        sway.set(2.5); soft.set(2600); wet.set(3500); cheeks.bandpass(250, 1.1, SR);
        sq1.bandpass(815, 14, SR); sq2.bandpass(1240, 11, SR);
        dirtBp.bandpass(520, 0.7, SR);
        sc1.bandpass(1180, 9, SR); sc2.bandpass(2360, 6, SR);
        ch1.bandpass(1450, 7, SR); ch2.bandpass(2900, 5, SR);

        const double perCycle = spec.kind == Kind::TwoStroke ? 2 : 1;
        const double shown = spec.litres * (spec.kind == Kind::Rotary ? 2 : 1);
        peakTorque = 95 * shown * perCycle * (1 + 0.8 * spec.boostBar);
        exFlowRef = shown * 1e-3 * perCycle * 1.1 * spec.redline / 120 * 0.42;
        if (spec.governed) exFlowRef *= 0.55 * (1 + spec.boostBar) / 0.42;      // big diesels breathe freely at any load: scale to full-boost flow
        gTop = spec.redline * 2 * PI / 60 / (spec.vmax / 3.6);
        rv = realVehicle(spec.name);
        if (rv.real) {
            // v6: alternate gearboxes are scaled so their top gear equals the real stock top gear.
            gTop = rv.gear[rv.n - 1] * rv.fd / rv.tyreR;
            etaNow = rv.eta;
            const double stallW = (spec.redline < 1500 ? 0.65 * spec.redline : clampd(0.45 * spec.redline, 1400.0, 4500.0)) * 2 * PI / 60;
            convC = 95 * spec.litres * (spec.kind == Kind::Rotary ? 2 : 1) * rv.kTq / (stallW * stallW);
        } else {
            const double stallW = clampd(0.45 * spec.redline, 1400.0, 4500.0) * 2 * PI / 60;
            convC = 95 * spec.litres * (spec.kind == Kind::Rotary ? 2 : 1) / (stallW * stallW);
        }
    }

    // Run on a virtual dyno for a moment and set each microphone to the same level,
    // so exLevel / inLevel / mechLevel mean the same thing for every engine.
    void calibrateLevels() {
        Engine t(spec, false);
        t.ignition = true; t.holdRpm = true; t.gasTarget = t.pedal = 1; t.heat = 1; t.turbo = 1;
        t.omega = spec.redline * 0.7 * 2 * PI / 60;
        double e = 0, i = 0, m = 0; int k = 0;
        OnePole hL, hR, hI; hL.set(35); hR.set(35); hI.set(35);
        const int warm = static_cast<int>(SR * 0.45), total = static_cast<int>(SR * 0.85);
        t.spec.exLevel = t.spec.inLevel = t.spec.mechLevel = 1; t.muteExtras = true;
        for (int s = 0; s < total; ++s) {
            double a, b, c, d; t.step(a, b, c, d);
            a = hL.hp(a); b = hR.hp(b); c = hI.hp(c);
            if (s > warm) { e += a * a + b * b; i += c * c; m += d * d; ++k; }
        }
        gEx = 1 / std::sqrt(e / k + 1e-12);
        gIn = 1 / std::sqrt(i / k + 1e-12);
        gMech = 1 / std::sqrt(m / k + 1e-12);
    }
    bool muteExtras = false;

    // ---- geometry ------------------------------------------------------------
    double volume(double deg) const {
        const double a = deg * PI / 180;
        if (spec.kind == Kind::Rotary) return Vc + Vd * 0.5 * (1 - std::cos(a));
        const double s = crankR * std::sin(a);
        return Vc + pistonA * (crankR + rodL - crankR * std::cos(a) - std::sqrt(rodL * rodL - s * s));
    }
    // Opening of a valve (smooth cam) or port (quick, square-ish) at an angle, 0..1.
    double opening(double ph, double open, double close) const {
        double u = (ph - open) / (close - open);
        if (u <= 0 || u >= 1) return 0;
        double s = std::sin(PI * u);
        return spec.kind == Kind::FourStroke ? s * s * (1.35 - 0.35 * s * s) : std::sqrt(s);
    }

    // ---- the driver's feet ----------------------------------------------------------
    static double travel(double now, double to, double secondsUp, double secondsDown) {
        return now + clampd(to - now, -DT / secondsDown, DT / secondsUp);
    }
    void pedals() {
        pedal       = travel(pedal, gasTarget, spec.pedalTime, spec.pedalTime * 0.55);
        brake       = travel(brake, brakeTarget, 0.25, 0.12);
        clutchPedal = travel(clutchPedal, clutchTarget, 0.09, 0.11);
    }

    // ---- gearbox: what the driver's hand, foot and the gearbox do during a shift ----------
    void beginShift(int to) {
        shiftFrom = gear; shiftTo = to; shifting = true; swapped = false; shiftT = matchedT = 0;
        quick = spec.shiftTime < 0.1 && gear > 0 && to > gear;
        if (dbox && dbox->dog && gear > 0 && to > 0) quick = true;      // v6: Lenco / B&J full-throttle shifts, up or down
        if (gear == 0) { bite = 0; locked = false; }
    }
    void swapGear() {
        gear = shiftTo; swapped = true; twist = 0;
        clunk = 6.0 + 9.0 * clampd(std::fabs(shaftT) / peakTorque, 0, 1);              // dogs / synchros engaging
        if (twoStage) clunk *= 1.8;
        if (convOn) clunk *= 0.5;                                                       // v6: automatic shift, no dogs                                                     // heavy dog engagement of a race gearbox
    }
    void finishShift() {
        shifting = false; autoWait = std::max(0.30, userHold); userHold = 0;
        if (queued) { const int q = queued; queued = 0; shift(q); }
    }
    void gearbox() {
        alpha += ((omega - lastOmega) / DT - alpha) * DT * 70; lastOmega = omega;          // crank acceleration
        want = pedal; cutSpark = false;
        double biteTo = 1, open = 0.045, close = 0.12;
        launchHold = spec.crackle >= 0.3 && !spec.diesel && ignition && gear == 1 && !shifting
                     && brake > 0.35 && pedal > 0.75 && vel < 0.7;
        hbLaunch = automatic && hand > 0.5 && ignition && gear > 0 && !shifting && vel < 0.7;

        if (shifting) {
            shiftT += DT;
            const double S = spec.shiftTime, idleW = spec.idle * 2 * PI / 60, redW = spec.redline * 2 * PI / 60;
            const double wt = std::max(wheel * ratio(shiftTo), idleW);                     // crank speed the new gear needs
            if (shiftTo == 0) {                                                            // out of gear
                biteTo = 0; open = 0.025;
                if (bite < 0.05 || gear == 0) { swapGear(); bite = 1; locked = false; finishShift(); }
            } else if (quick) {                                                            // sequential / dual clutch, foot stays down
                cutSpark = !(swapped && omega < wt * 1.05) && shiftT < S * 1.2 + 0.15;
                open = S * 0.3; close = S * 0.6;
                biteTo = swapped ? 1 : 0;
                if (!swapped && bite < 0.1 && shiftT > S * 0.5) { swapGear(); locked = true; }
                if (swapped && bite > 0.99 && !cutSpark) finishShift();
            } else if (shiftTo > shiftFrom && shiftFrom > 0) {                              // foot lifts, clutch, lever, clutch, foot down
                want = swapped ? pedal * smooth01((bite - 0.25) / 0.6) : 0;
                biteTo = swapped || shiftT < 0.03 ? 1 : 0;
                close = S * 0.8;
                if (!swapped && bite < 0.05 && shiftT > S * 0.6) { swapGear(); locked = wt > idleW * 1.1; }
                if (swapped && bite > 0.99) finishShift();
            } else {                                                                       // down: blip the gas to match revs
                if (!swapped && bite < 0.05 && shiftT > S * 0.5) { swapGear(); locked = wt > idleW * 1.1; bite = 0; }
                const double ahead = omega + alpha * 0.050;                                 // where the revs are heading
                if (std::fabs(omega - wt) < 0.030 * redW) matchedT += DT;
                const bool ready = swapped && (matchedT > 0.012 || shiftT > S + 0.50);
                biteTo = ready ? 1 : 0; close = 0.10;
                const double blip = clampd(9.0 * (wt * 1.01 - ahead) / redW + 0.05, 0, 0.95);
                want = ready ? std::max(pedal * smooth01((bite - 0.2) / 0.6), blip * (1 - bite) * 0.4) : blip;
                if (ready && bite > 0.99) finishShift();
            }
        } else if (automatic) automaticShifts();
        bite = travel(bite, biteTo, close, open);

        // Traction control: closes the throttle a little and drops the odd spark.
        if (tcOn && gear > 0 && !launchHold && pedal > 0.03) {
            const double over = slip - 0.17;                                            // aim for the peak of the tyre's grip
            tcHeld = clampd(tcHeld + over * DT * (over > 0 ? 9 : 14), 0, 0.8);
            tcCut = clampd(tcHeld + 0.6 * over, 0, 0.9) * (tcHeld > 0 ? 1 : 0);
        } else tcHeld = tcCut = 0;
        want *= 1 - 0.8 * tcCut;
    }
    void automaticShifts() {
        if (autoWait > 0) { autoWait -= DT; return; }
        const double red = spec.redline;
        // v6: with a torque converter the engine turns faster than the gearbox input while it slips, so
        // upshifts are decided from the gearbox input speed (road speed), otherwise it hunts up and down.
        const double r = rpm();
        if (!ignition || r < spec.idle * 0.7) return;
        if (gear == 0) { if (pedal > 0.03) shift(+1); return; }
        const double up = std::max(spec.idle * 1.8, red * (0.29 + 0.685 * pedal));
        const double down = red * std::max(0.17 + 0.55 * pedal, brake > 0.1 ? 0.32 + 0.34 * brake : 0.0);
        if (gear < spec.gears && locked && pedal > 0.02 && r > up && std::fabs(slip) < 0.25) shift(+1);
        // v6: a slipping converter keeps engine rpm up right after an upshift; judge the downshift by road speed too.
        else if (gear > 1 && gearRpm(gear - 1) < down && !(convOn && rpm() > down)) shift(-1);
    }

    // ---- idle control, limiter, turbo --------------------------------------------------
    void controls() {
        const double r = rpm(), red = spec.redline;
        thrLP += (want > thrLP ? kOpen : kClose) * (want - thrLP);

        // Idle governor: bleeds in just enough air (diesel: fuel) to keep the engine turning.
        const double err = clampd((spec.idle - r) / spec.idle, -1, 1);
        rateLP += ((r - lastRpm) / (DT * spec.idle) - rateLP) * DT * 12;    // idle speeds gained per second
        lastRpm = r;
        if (ignition && !holdRpm && r < spec.idle * 2.2 && thrLP < 0.03 && catchT <= 0 && !(gear > 0 && locked))
            idleTrim = clampd(idleTrim + clampd(err, -0.3, 0.4) * DT * (spec.diesel ? 0.35 : 0.014), 0.0005, spec.diesel ? 0.45 : 0.08);
        if (spec.governed) { thr = governor(r, red); idleAir = 0; }
        else if (spec.diesel) { thr = clampd(std::max(thrLP, clampd(idleTrim + 0.30 * err, 0, 0.5)), 0, 1); idleAir = 0; }
        else             { thr = clampd(thrLP, 0, 1); idleAir = clampd(idleTrim + 0.012 * err - 0.002 * rateLP, 0, 0.12); }
        idleSpark = r < spec.idle * 1.5 && thr < 0.05 ? clampd(1 + 2.5 * err, 0.45, 1.25) : 1;
        if (!ignition) thr = idleAir = 0;

        // Rev limiter: cuts the spark until the revs have dropped a little. Holding the brake
        // and the gas in first gear uses it as launch control, at a lower speed.
        const double lim = launchHold ? spec.idle + 0.42 * (red - spec.idle) : spec.governed ? red * 1.08 : red;   // governed: overspeed trip only
        if (limiting) { limitHold -= DT; if (limitHold <= 0 && r < lim * 0.978) limiting = false; }
        else if (r > lim && !holdRpm) { limiting = true; limitHold = 0.012; }

        // Overrun: most injected engines stop fuelling when you lift off, and ease it back in near idle.
        overrun = want < 0.02 && thrLP < 0.08 && !spec.diesel && r > spec.idle * (overrun ? 1.5 : 2.0);
        fuelCut = clampd(fuelCut + DT * (overrun ? 7.0 : (want > 0.02 ? -40.0 : -4.0)), 0, 1);
        if (catchT > 0) catchT -= DT;                                   // still cranking, not caught yet
        spark = ignition && !cutSpark && !limiting && catchT <= 0;

        if (starter > 0) { starter -= DT; if (r > spec.idle * 0.7) starter = 0; }
        else if (ignition && !holdRpm && r < spec.idle * 0.35) starter = 2.0;          // about to stall: crank it again

        // Forced induction
        if (spec.blown == Blown::Turbo) {
            double drive = clampd(exFlow / exFlowRef, 0, 1.6);
            double target = std::min(1.0, std::pow(drive, 0.8) * (0.25 + 0.75 * thr));
            if (spec.uniflow) target *= clampd(r / red, 0, 1);     // much of the flow is cool scavenge air: the turbine lives on fuel burnt per second
            double tau = (target > turbo ? 0.55 : 0.85) * spec.spool;
            turbo += (target - turbo) * DT / tau;
            boost = spec.boostBar * 1e5 * turbo * turbo;
            wgThr += (want - wgThr) * DT * 14;
            wgThrSlow += (want - wgThrSlow) * DT * 2.5;
            if (((lastThr - thrLP > 0.35) || (wgThrSlow - wgThr > 0.30)) && boost > 0.22e5 && bovT <= 0 && spec.bov != Valve::None) {
                bovT = spec.bov == Valve::BlowOff ? 0.55 : 0.95;
                bovAmp = clampd(boost / (spec.boostBar * 1e5), 0, 1); bovPhase = 0;
                if (spec.bov == Valve::BlowOff) turbo *= 0.8;
            }
            lastThr += (thrLP - lastThr) * DT * 9;
            // Wastegate: opens to vent exhaust past the turbine when boost reaches the target, and
            // bangs open on a lift. Modelled as sound only; boost itself is unchanged.
            const double bN = spec.boostBar > 0 ? boost / (spec.boostBar * 1e5) : 0;
            const double regulating = clampd((bN - 0.62) / 0.25, 0, 1) * clampd(thr * 1.5, 0, 1);
            wgHold += (regulating - wgHold) * DT * 6;
            const bool lifted = (lastThr - thrLP > 0.25) || (wgThrSlow - wgThr > 0.25);
            if (lifted && bN > 0.25 && wgCool <= 0) { wgRel = clampd(bN, 0, 1); wgCool = 0.5; wgChatRate = 26 + 20 * rng.uni(); }
            if (wgCool > 0) wgCool -= DT;
            wgRel *= std::exp(-DT / 0.28);
            const double wantVent = std::max(wgHold * 0.55, wgRel);
            wgVent += (wantVent - wgVent) * DT * (wantVent > wgVent ? 60 : 8);
        } else if (spec.blown == Blown::Roots) {
            boost = spec.boostBar * 1e5 * smooth01(thr * 1.3) * clampd(r / red * 1.8, 0, 1);
        }
        if (spec.uniflow) {
            // No crankcase pumping, so it cannot breathe without a blower: the crank drives one through gears.
            // With a turbo, the same gears turn the compressor until the exhaust can spin it faster.
            boost = std::max(boost, spec.airbox * 1e5 * r / red);
            if (spec.blown == Blown::Turbo && spec.boostBar > 0) turbo = std::max(turbo, std::sqrt(boost / (spec.boostBar * 1e5)));
        }
        double load = clampd(exFlow / exFlowRef, 0, 1);
        heat += (load - heat) * DT * 1.2;
    }
    // Speed governor of a locomotive or generator set: the pedal is the speed lever. Returns the fuel, 0..1.
    double governor(double r, double red) {
        if (holdRpm) return thrLP;                                      // dyno: the brake holds the speed, the pedal is the fuel
        const double err = (spec.idle + thrLP * (red - spec.idle) - r) / red, fuel = govTrim + 20 * err;
        if (ignition && catchT <= 0 && ((fuel < 1 && err > 0) || (fuel > 0 && err < 0))) govTrim = clampd(govTrim + 8 * err * DT, 0, 1);
        return clampd(fuel, 0, r < spec.idle * 0.7 ? 0.4 : 1.0);        // a little fuel is enough to start on
    }
    bool spark = false;
    double kOpen = 0, kClose = 0;                                       // throttle plate speed

    // ---- combustion ------------------------------------------------------------
    // Called once per cycle: decides how much heat this charge will release and when.
    void armCombustion(Cylinder& c) {
        const double n = clampd(rpm() / spec.redline, 0, 1);
        const double fresh = clampd(c.mf / std::max(c.m, 1e-9), 0, 1), residual = 1 - fresh;
        const double fuelMix = 2.55e6;                                   // J per kg of mixture
        double eff = 1, late = 0;
        c.burning = false;

        if (spec.diesel) {
            if (!ignition || limiting || catchT > 0) return;
            double full = c.mf * 1.75e6;
            c.Q = full * std::min(1.0, thr) * (1 + spec.burnVar * rng.gauss()) * c.trim;
            if (!spec.governed && rpm() > spec.redline * 0.97) c.Q *= clampd((spec.redline * 1.03 - rpm()) / (spec.redline * 0.06), 0, 1);
            c.burnStart = -9 - 7 * n; c.burnDur = 62;
            c.burning = c.Q > 0; c.xb = 0;
            c.mf *= 1 - 0.9 * clampd(c.Q / std::max(full, 1e-9), 0, 1);      // oxygen used up
            return;
        }
        // Exhaust gas left in the cylinder slows and sometimes kills the burn -> lumpy idle.
        double dil = clampd((residual - 0.16) / 0.40, 0, 1);
        // Combustion is steadier at full load than at idle.
        const double steady = 1 - 0.65 * clampd(pPlenum / PATM, 0, 1);
        eff = 1 - 0.45 * dil + (spec.burnVar * steady * 1.4 + 0.16 * dil) * rng.gauss();
        bool fire = spark && !(rng.uni() < (dil - 0.62) * 0.9) && !(rng.uni() < tcCut * 0.5);

        if (fire && fuelCut > 0) {
            // On the overrun a crackle tune fires a few cylinders very late, straight into the exhaust.
            if (rng.uni() < spec.crackle * ev.lateMul * 0.45 * fuelCut) { late = 48 + 25 * rng.uni(); eff *= 0.95; }
            else if (rng.uni() < fuelCut) { banks[c.s.bank].fuel += c.mf * spec.crackle * 0.6; return; }
        }
        if (!fire) {
            if (catchT <= 0) banks[c.s.bank].fuel += c.mf * (0.25 + spec.crackle);        // unburnt mixture leaves
            return;
        }
        c.Q = c.mf * fuelMix * clampd(eff, 0.1, 1.25) * c.trim * idleSpark;
        double adv = 9 + 17 * n + 6 * (1 - clampd(pPlenum / PATM, 0, 1)) - 6 * dil;
        if (spec.boostBar > 0) adv -= 5 * boost / (spec.boostBar * 1e5);
        c.burnStart = -adv + late;
        c.burnDur = spec.burnDur * (1 + 0.55 * dil) * (1 + 0.08 * steady * rng.gauss());
        c.burning = true; c.xb = 0;
        c.mf *= 0.02;                                                    // burnt: no longer fresh mixture
    }

    double burnHeat(Cylinder& c, double ph) {                            // ph: -360..360 around TDC
        if (!c.burning || ph < c.burnStart) return 0;
        double u = (ph - c.burnStart) / c.burnDur, x;
        if (u >= 1) { x = 1; c.burning = false; }
        else {
            x = 1 - std::exp(-6 * u * u * u);
            if (spec.diesel) {                                           // premixed "clack", then the slow burn
                double p = clampd(u / 0.085, 0, 1);
                double share = 0.34 - 0.20 * thr;
                x = share * p * p * (3 - 2 * p) + (1 - share) * (1 - std::exp(-4.6 * u));
            }
        }
        double dq = c.Q * std::max(0.0, x - c.xb);
        c.xb = std::max(c.xb, x);
        return dq;
    }

    // Shared by all engine types: compression/expansion, heat release, wall losses, crank torque.
    void compress(Cylinder& c, double Vn, double ph, double dTheta, double under, double& torque, double& knock) {
        const double P0 = c.P, r = (Vn - c.V) / Vn;
        c.P *= 1 - GAM * r + 0.5 * GAM * (GAM - 1) * r * r;
        double dq = burnHeat(c, ph);
        c.T = c.P * Vn / (c.m * RGAS);
        const double hA = 1500 * pistonA * (0.25 + c.P * 4e-7) * (0.4 + omega * 2.2e-3);
        dq -= hA * (c.T - 460) * DT * 2.2;
        c.P += (GAM - 1) * dq / Vn;
        if (c.P < 3000) c.P = 3000;
        if (dTheta > 1e-7) torque += (0.5 * (P0 + c.P) - under) * (Vn - c.V) / dTheta;
        knock += c.P - P0;
        c.V = Vn;
    }

    void exhaustFlow(Cylinder& c, double A) {
        Header& h = headers[c.header];
        if (A <= 1e-9) { c.Ux = 0; return; }
        double Up;
        const double Pp = PATM + 2 * h.pipe.outB + h.pipe.Z * (h.Ulast - c.Ux);
        const double md = valveFlow(c.P, c.T, c.V, Pp, 850, h.pipe.Z, A, Up);
        moveMass(c, md, 850, 0);
        Up *= (1 + 0.04 * spec.exNoise * rng.bi());               // turbulent jet at the valve
        c.Ux = Up; h.U += Up;
        exFlow += std::max(0.0, md) * DT * 6;
    }

    // Move mass across a cylinder boundary (md > 0 leaves). fresh: share of incoming gas that can burn.
    void moveMass(Cylinder& c, double md, double Tin, double fresh) {
        const double dm = md * DT;
        if (dm >= 0) {
            double f = std::min(0.5, dm / c.m);
            c.P -= GAM * RGAS * c.T * dm / c.V;
            // Two-stroke ports aim the fresh charge away from the exhaust, so mostly burnt gas leaves first.
            const double lost = spec.kind == Kind::TwoStroke ? 0.3 : 1.0;
            c.m *= 1 - f; c.mf = std::min(c.mf * (1 - f * lost), c.m * 0.97);
        } else {
            c.P -= GAM * RGAS * Tin * dm / c.V;
            c.m -= dm; c.mf -= dm * fresh;
        }
        c.P = std::max(c.P, 3000.0);
        c.T = c.P * c.V / (c.m * RGAS);
    }

    // ---- four-stroke piston and rotary -------------------------------------------
    void stepFourStroke(Cylinder& c, double dTheta, double& torque, double& knock, double& runnerFlow) {
        double sh = thetaDeg - c.s.fireDeg;
        if (sh < 0) sh += cycle;
        const double a = sh * norm;                                      // 0..720, 0 = firing TDC
        const double ph = a > 360 ? a - 720 : a;
        if (c.lastPh < -75 && ph >= -75) armCombustion(c);
        valveTicks(c, a);
        c.lastPh = ph;

        compress(c, volume(a), ph, dTheta, PATM, torque, knock);
        exhaustFlow(c, Aex * opening(a, spec.evo, spec.evc));

        c.runner.arrive(1.0);
        double Up = 0;
        const double Aiv = Ain * opening(a, spec.ivo, spec.ivc);
        if (Aiv > 1e-9) {
            const double Pp = PATM + 2 * c.runner.outB;
            const double md = valveFlow(c.P, c.T, c.V, Pp, 315, c.runner.Z, Aiv, Up);
            intakeMass(c, md);
        }
        finishRunner(c, Up, runnerFlow);
    }

    void intakeMass(Cylinder& c, double md) {
        if (md >= 0) { c.back += md * DT * (1 - c.mf / c.m); moveMass(c, md, 315, 1); }
        else {
            double burnt = std::min(c.back, -md * DT);                    // re-breathes its own exhaust first
            c.back -= burnt;
            moveMass(c, md, 315 + 250 * burnt / std::max(1e-12, -md * DT), 1 - burnt / std::max(1e-12, -md * DT));
        }
    }
    void finishRunner(Cylinder& c, double Up, double& runnerFlow) {
        const double plen = pPlenum - PATM;
        const double inF = c.runner.outB + c.runner.Z * Up;
        const double inB = plen - c.runner.outF;
        runnerFlow += (c.runner.outF - inB) * c.runner.Y;
        c.runner.send(inF, inB);
    }

    // ---- two-stroke: ports plus crankcase pumping ----------------------------------
    void stepTwoStroke(Cylinder& c, double dTheta, double& torque, double& knock, double& runnerFlow) {
        double a = thetaDeg - c.s.fireDeg;
        if (a < 0) a += 360;
        const double ph = a > 180 ? a - 360 : a;
        if (c.lastPh < -75 && ph >= -75) armCombustion(c);
        c.lastPh = ph;

        const double Vn = volume(a);
        const double Vcc = 2.5 * Vd - (Vn - Vc), VccOld = 2.5 * Vd - (c.V - Vc);
        c.Pcc *= std::pow(VccOld / Vcc, 1.35);
        compress(c, Vn, ph, dTheta, c.Pcc, torque, knock);
        exhaustFlow(c, Aex * 2.3 * opening(a, spec.evo, 360 - spec.evo));

        // transfer ports: crankcase -> cylinder
        const double At = Ain * 1.9 * opening(a, spec.ivo, 360 - spec.ivo);
        if (At > 1e-9) {
            double U;
            const double md = valveFlow(c.P, c.T, c.V, c.Pcc, 330, GAM * c.Pcc * DT / Vcc, At, U);
            intakeMass(c, md);
            c.Pcc += GAM * RGAS * 330 * md * DT / Vcc;
        }
        // reed valve: intake -> crankcase, one way only
        c.runner.arrive(1.0);
        double Up = 0;
        const double Pp = PATM + boost + 2 * c.runner.outB;   // parts build: a blower/turbo feeds the crankcase too
        if (Pp > c.Pcc) {
            const double md = valveFlow(c.Pcc, 330, Vcc, Pp, 305, c.runner.Z, Ain * 1.1, Up);
            c.Pcc -= GAM * RGAS * 305 * md * DT / Vcc;
        }
        finishRunner(c, Up, runnerFlow);
    }

    // ---- uniflow two-stroke: exhaust valves in the head, liner ports fed from the airbox ----
    // Air enters at the bottom and pushes the burnt gas out at the top. The plenum is the airbox.
    void stepUniflow(Cylinder& c, double dTheta, double& torque, double& knock, double& runnerFlow) {
        double a = thetaDeg - c.s.fireDeg;
        if (a < 0) a += 360;
        const double ph = a > 180 ? a - 360 : a;
        const double shut = spec.evc - 360;
        if (c.lastPh < -75 && ph >= -75) armCombustion(c);
        if (c.lastPh < -8 && ph >= -8 && c.burning) tick += 0.5 + 0.4 * rng.uni();         // unit injector
        if (c.lastPh < shut && ph >= shut) tick += 0.35 + 0.3 * rng.uni();                 // exhaust valves seat
        c.lastPh = ph;

        compress(c, volume(a), ph, dTheta, PATM, torque, knock);
        const double u = clampd((a - spec.evo) / (spec.evc - spec.evo), 0, 1);
        exhaustFlow(c, Aex * 1.5 * std::min(1.0, 1.25 * std::sin(PI * u)));                // a poppet cam that dwells wide open

        c.runner.arrive(1.0);
        double Up = 0;
        const double Ap = Ain * 1.7 * opening(a, spec.ivo, 360 - spec.ivo);
        if (Ap > 1e-9) intakeMass(c, valveFlow(c.P, c.T, c.V, PATM + 2 * c.runner.outB, 330, c.runner.Z, Ap, Up));
        finishRunner(c, Up, runnerFlow);
    }

    // ---- intake manifold, throttle and air inlet -------------------------------------
    void stepIntake(double runnerFlow, double& in) {
        duct.arrive(1.0);
        // The duct's engine end is at the throttle, its far end is the open inlet.
        const double open = spec.diesel ? 1.0 : std::min(1.0, 0.0004 + idleAir + std::pow(thr, 1.7));
        double Ud = 0;
        const double md = valveFlow(pPlenum, 320, Vpl, PATM + boost + 2 * duct.outB, 310, duct.Z, Athr * open, Ud);
        const double Pup = md >= 0 ? pPlenum : PATM + boost + 2 * duct.outB;
        pPlenum += 1.4 * DT / Vpl * (runnerFlow * pPlenum - md / std::max(1e-3, Pup) * RGAS * 312 * Pup);
        if (omega < 5) pPlenum += (PATM - pPlenum) * DT * 3;
        pPlenum = clampd(pPlenum, 0.12 * PATM, 6 * PATM);
        throttleFlow += 0.02 * (-md - throttleFlow);

        const double hiss = inNoise.lp(rng.bi()) * std::fabs(Ud) * duct.Z * 0.05;
        const double back = -ductTip.lp(duct.outF) * 0.96;
        in = duct.outF + back + hiss;
        duct.send(duct.outB + duct.Z * Ud, back);
    }

    // ---- exhaust system ----------------------------------------------------------------
    void stepExhaust(double& exL, double& exR) {
        exL = exR = 0;
        exFlow -= exFlow * DT * 6;
        for (auto& b : banks) {                                            // headers meet at the collector
            Pipe& p0 = b.pipes[0];
            double num = p0.Y * p0.outB, den = p0.Y;
            for (int h : b.heads) { num += headers[h].pipe.Y * headers[h].pipe.outF; den += headers[h].pipe.Y; }
            b.pj = (2 * num + afterfire(b)) / den;
        }
        const size_t np = banks[0].pipes.size();
        for (auto& b : banks) for (int h : b.heads) {
            Header& H = headers[h];
            H.pipe.send(H.pipe.outB + H.pipe.Z * H.U, b.pj - H.pipe.outF);
            H.Ulast = H.U;
        }
        for (auto& b : banks) b.fIn = b.pj - b.pipes[0].outB;

        for (size_t k = 0; k < np; ++k) {
            if (k + 1 < np) {
                double avg = 0;
                for (auto& b : banks) {
                    Pipe &p = b.pipes[k], &q = b.pipes[k + 1];
                    b.pj = 2 * (p.Y * p.outF + q.Y * q.outB) / (p.Y + q.Y);
                    avg += b.pj;
                }
                avg /= static_cast<double>(banks.size());
                const double mix = static_cast<int>(k) == spec.crossAfter ? spec.crossMix : 0;
                for (auto& b : banks) {
                    Pipe &p = b.pipes[k], &q = b.pipes[k + 1];
                    const double pj = b.pj + mix * (avg - b.pj);
                    const double nextIn = pj - q.outB;
                    p.send(b.fIn, pj - p.outF);
                    b.fIn = nextIn;
                }
            } else {
                for (auto& b : banks) {                                    // the tailpipe tip
                    Pipe& p = b.pipes[k];
                    const double back = b.tip.lp(p.outF) * (steadyVoiced ? ev.refl : -0.88);
                    double rad = p.outF + back;
                    const double flow = std::fabs(p.outF - back);
                    double nz = b.n1.lp(rng.bi()); nz -= b.n2.lp(nz);
                    rad += nz * flow * 0.022 * spec.exNoise;
                    p.send(b.fIn, back);
                    rad = b.air.lp(rad);
                    if (steadyVoiced) {
                        if (ev.lpHz < 12000) rad = b.stLp2.lp(b.stLp1.lp(rad));
                        if (ev.bodyHz > 0) rad = b.stBody.run(rad);
                        if (ev.packHz > 0) rad = b.stPack.run(rad);
                        rad *= ev.amp > 1.0 ? 1.0 + 0.25 * (ev.amp - 1.0) / 0.45 : (ev.amp < 0.9 ? 0.9 : 1.0);
                    }
                    exL += rad * b.panL; exR += rad * b.panR;
                }
            }
        }
    }

    // Unburnt mixture lighting up in the hot exhaust: the pops and bangs.
    double afterfire(Bank& b) {
        if (exhNow != Exh::Default) return afterfireTyped(b);
        b.fuel -= b.fuel * DT * 1.6;
        if (b.popEnv < 0.02) {
            const double unit = Vd * 1.2;
            const double f = b.fuel / unit;
            if (f > 0.15 && heat > 0.12 && rng.uni() < DT * std::min(f, 6.0) * 7.0 * (0.15 + spec.crackle)) {
                b.popAmp = std::min(f, 4.0) * (0.25 + rng.uni()) * unit * 55000;
                b.popEnv = b.popTail = 1; b.popRise = 0; b.popTau = 0.0010 + 0.0022 * rng.uni();
                b.fuel *= 0.35;
            }
        }
        if (b.popTail <= 1e-4) return 0;
        b.popEnv  -= b.popEnv * DT / b.popTau;
        b.popTail -= b.popTail * DT / (b.popTau * 4);
        b.popRise += (1 - b.popRise) * DT / 0.00012;
        // The burning pocket swells, then shrinks again as it cools: a crack, not a thud.
        // Limited so it never exceeds a strong blowdown pulse.
        const double swell = (b.popEnv - 0.25 * b.popTail) * b.popRise;
        return clampd(b.popAmp * 1.25 * swell, -0.25, 0.60) * (1 + 0.5 * rng.bi());
    }

    // The same idea, voiced by the exhaust type:
    //  - a silencer keeps the gas hot and slow, so leftover mixture gathers and burns in soft,
    //    low thumps, and the muffler soaks up what crack is left;
    //  - an open pipe or open headers let each pocket burn as a hard, short bark;
    //  - behind a turbo only part of a pocket burns at once, so the rest keeps crackling:
    //    the run of sharp crackles of a turbo car on the overrun.
    double afterfireTyped(Bank& b) {
        b.fuel -= b.fuel * DT * ev.cool;
        if (b.popEnv < 0.02) {
            const double unit = Vd * 1.2 * ev.pocket;
            const double f = b.fuel / unit;
            if (f > 0.15 && heat > 0.12 && rng.uni() < DT * std::min(f, 6.0) * 7.0 * (0.15 + spec.crackle) * ev.burnRate) {
                b.popAmp = std::min(f, 4.0) * (0.25 + rng.uni()) * unit * 55000 * ev.amp;
                b.popEnv = b.popTail = 1; b.popRise = 0; b.popTau = (0.0010 + 0.0022 * rng.uni()) * ev.tau;
                b.fuel *= 1 - ev.burnShare;
                b.popped += 1;
            }
        }
        if (b.popTail <= 1e-4) return 0;
        b.popEnv  -= b.popEnv * DT / b.popTau;
        b.popTail -= b.popTail * DT / (b.popTau * 4);
        b.popRise += (1 - b.popRise) * DT / (ev.rise * 0.001);
        const double swell = (b.popEnv - 0.25 * b.popTail) * b.popRise;
        double y = clampd(b.popAmp * 1.25 * swell, -0.25, 0.60) * (1 + 0.5 * rng.bi());
        y = b.popLp.lp(y);
        if (ev.hpHz > 0) y = b.popHp.hp(y);
        if (ev.bodyHz > 0 && ev.bodyDb != 0) y = b.popBody.run(y);
        return y;
    }

    // ---- a loose flap ---------------------------------------------------------------------
    // Gas pressure pushes the flap open, the pressure drops, the flap slaps shut, and again.
    // Nothing times it: the pitch comes from its tension, which is never steady.
    double flapSound() {
        const double n = clampd(rpm() / spec.redline, 0, 1);
        tank += DT * (thr > 0.05 ? (0.25 - tank) / 3.0 : (1 - tank) / 1.2);               // a long one runs out of pressure
        if (leak > 0) leak -= DT; else if (thr < 0.05 && rng.uni() < DT * 0.35) leak = 0.05 + 0.15 * rng.uni();
        const double to = std::sqrt(thr) * (1.3 + 1.7 * tank) * (spark ? 1 : 0.3) + (leak > 0 ? 1.25 : 0);
        push += (to - push) * DT / (to > push ? 0.02 : 0.25);

        const double tune = (50 + 45 * n) * (0.45 + 0.35 * std::min(push, 3.0)) * std::exp(30 * sway.lp(rng.bi()));      // Hz
        const double w = 2 * PI * tune, open = 0.1 * std::tanh(25 * std::max(0.0, flapX)), flow = open * std::sqrt(gut);
        gut = std::max(0.0, gut + DT * (90 * (push - gut) - 3500 * flow));
        const bool shut = flapX < 0;
        flapV += DT * (w * w * (gut - grip - flapX * (shut ? 4 : 1)) - w * (shut ? 1.6 : 0.25) * flapV);
        flapX += DT * flapV;
        if (!shut && flapX < 0) grip = 1 + 0.22 * rng.uni() * (rng.uni() < 0.12 * (1.6 - tank) ? 2 : 1);                  // sticks a little differently each time

        const double jet = flow * (1 + 0.10 * wet.lp(rng.bi()));                           // the air is turbulent
        const double y = soft.lp((jet - flowWas) * SR / 2000); flowWas = jet;
        return y + 0.7 * cheeks.run(y);
    }

    // ---- crankshaft, clutch, gearbox, car -----------------------------------------------
    double rvFdOverR() const {
        // overall ratio per unit of gearbox ratio: real final drive / tyre radius; otherwise the v5 top gear.
        if (rv.real) return rv.fd / rv.tyreR;
        return gTop;
    }
    bool p_stockBox() const { return !dbox && boxStyle == 0 && fitted.gbox <= 0; }
    double ratio(int g) const {
        if (g <= 0) return 0;
        return baseRatio(g) * finalMul * gearMul[std::min(g, 18)];
    }
    double baseRatio(int g) const {
        if (g <= 0) return 0;
        if (spec.gears == 1) return gTop;
        if (dbox) return dbox->r[std::min(g, dbox->gears) - 1] * rvFdOverR();
        if (rv.real && p_stockBox()) return rv.gear[std::min(g, rv.n) - 1] * rv.fd / rv.tyreR;
        if (boxStyle == 10) {
            // Ford 10R80-style ratios. 7th is 1:1; the stock top gear sits at 7th, so 8th-10th are overdrives
            // and cruising rpm drops. First is a little taller than the stock first.
            static const double r10[10] = {4.70, 2.99, 2.15, 1.77, 1.52, 1.28, 1.00, 0.85, 0.69, 0.64};
            return gTop * r10[std::min(g, 10) - 1];
        }
        if (boxStyle == 16) {
            // 18-wheeler style: 16 close steps over a wide spread (about 15.5:1), top gear = stock top gear.
            const double spread16 = 15.5;
            const double u = static_cast<double>(16 - std::min(g, 16)) / 15.0;
            return gTop * std::pow(spread16, u);
        }
        double u = static_cast<double>(spec.gears - g) / (spec.gears - 1);
        return gTop * std::pow(spec.spread, std::pow(u, 1.12));
    }
    void stepCrank(double gasTorque) {
        const double n = omega * 60 / (2 * PI) / spec.redline;
        const double vol = spec.litres * 1e-3 * (spec.kind == Kind::Rotary ? 2 : 1);
        const double fmep = (0.55 + 0.45 * n + 0.75 * n * n) * 1e5 * spec.friction;
        const double strokes = spec.kind == Kind::TwoStroke ? 2 * PI : 4 * PI;
        double T = gasTorque;
        double drag = fmep * vol / strokes;
        if (spec.blown == Blown::Roots) drag += 0.10 * boost * vol / strokes * 4;
        T -= omega > 0.5 ? drag : drag * omega * 2;
        if (rv.real) T *= rv.kTq;                   // v6: torque calibration (after the audio path has used the pressures)

        if (starter > 0) {
            const double cranking = 27.0;                                   // rad/s, about 260 rpm
            T += std::max(0.0, cranking * 1.25 - omega) * peakTorque * 0.09;
        }
        torqueLP += (T - torqueLP) * DT * 14;
        showT += (T - showT) * DT * 5;

        double load = 0;
        if (spec.propeller) {
            const double wr = spec.redline * 0.97 * 2 * PI / 60;
            load = peakTorque * 0.92 * (omega / wr) * (omega / wr);
        } else {
            if (convOn) { load = converterTorque(); stepCar(driveOut * ratio(gear) * etaNow); }
            else { load = clutchTorque(); stepCar(load * ratio(gear) * etaNow); }
        }
        if (!holdRpm) omega = std::max(0.0, omega + (T - load) / spec.inertia * DT);
    }

    // The clutch is a friction plate in series with a springy driveline. It locks once both
    // sides turn together, and slips when asked for more torque than it is clamped for.
    double clutchTorque() {
        if (gear == 0) { twist = shaftT = 0; locked = false; return 0; }
        const double idleW = spec.idle * 2 * PI / 60, redW = spec.redline * 2 * PI / 60;
        const double wg = wheel * ratio(gear), d = omega - wg;
        double engage = bite * (1 - smooth01(clutchPedal * 1.15));
        if (locked && !shifting && (wg < idleW * 0.90 || (pedal < 0.03 && wg < idleW * 1.12))) locked = false;
        if (!locked) {                                                    // pulling away: hold the revs up and let it slip
            const double lift = std::pow(pedal, 1.3);
            const double bitePoint = idleW * 1.42 * (1 - lift) + (idleW + 0.34 * (redW - idleW)) * lift;
            engage *= (launchHold || hbLaunch) ? 0 : smooth01((omega - 0.82 * bitePoint) / (0.55 * bitePoint));
            if (std::fabs(d) < 0.012 * redW && wg > idleW * 1.15 && bite > 0.9 && clutchPedal < 0.1) locked = true;
        }
        const double cap = peakTorque * 2.3 * engage * std::sqrt(engage);
        if (cap < 1e-6) { twist = shaftT = 0; return 0; }
        const double wn = 2 * PI * (3.6 + 0.9 * gear), K = spec.inertia * wn * wn, C = 2 * 0.24 * spec.inertia * wn;
        twist += d * DT;
        double Ts = K * twist + C * d;
        if (std::fabs(Ts) > cap) { Ts = Ts > 0 ? cap : -cap; twist = (Ts - C * d) / K; }
        shaftT = Ts;
        return Ts;
    }

    // v6: simple torque converter. Pump torque grows with engine speed and slip; below the coupling
    // point the turbine gets more torque than the pump takes (stall ratio 2.0, fading to 1.0 at 90% speed ratio).
    // Lockup (TH400 option) locks the converter to the engine once the turbine turns at 90% of engine speed.
    double converterTorque() {
        if (gear == 0) { twist = shaftT = 0; convLocked = false; driveOut = 0; return 0; }
        const double wt = wheel * ratio(gear);
        const double we = std::max(omega, 1.0);
        const double sr = wt / we;
        if (convLockup) {
            if (convLocked && (wt < spec.idle * 2 * PI / 60 * 0.9)) convLocked = false;
            if (!convLocked && sr > 0.90 && wt > spec.idle * 2 * PI / 60 * 1.3) convLocked = true;
        } else convLocked = false;
        if (convLocked) {
            const double d = omega - wt;
            const double wn = 2 * PI * 6.0, K = spec.inertia * wn * wn, C = 2 * 0.3 * spec.inertia * wn;
            twist += d * DT;
            double Ts = K * twist + C * d;
            const double cap = peakTorque * 3.0;
            if (std::fabs(Ts) > cap) { Ts = Ts > 0 ? cap : -cap; twist = (Ts - C * d) / K; }
            shaftT = Ts; driveOut = Ts; locked = true;
            return Ts;
        }
        locked = true;                                   // a converter never needs the clutch to "lock" for shifts
        twist = 0;
        double Tp;
        if (sr < 1.0) Tp = convC * we * (we - wt);                          // driving
        else Tp = -0.35 * convC * wt * (wt - we);                          // coasting: light engine braking
        const double mult = sr < 1.0 ? 1.0 + 1.0 * clampd((0.90 - sr) / 0.90, 0, 1) : 1.0;
        shaftT = Tp;
        driveOut = Tp * mult;
        return Tp;
    }

    // v4: brake curve. Brake force rises gently through most of the pedal/trigger travel and climbs steeply
    // only near the end. At 97% pull the force is just under the level where the tyres reach their limit on
    // this vehicle and tyre, so ABS and wheel lock start around 97% pull. Full pull is unchanged (force 1).
    double brakeCurve(double pull) const {
        pull = clampd(pull, 0, 1);
        const double brakeK = std::max(std::min(9.0, spec.grip * 10.5), 1.20 * 9.81 * spec.grip);
        const double lockAt = std::min(1.0, 9.81 * spec.grip / brakeK);
        const double knee = 0.97, atKnee = lockAt * 0.95;
        if (pull <= knee) return atKnee * std::pow(pull / knee, 1.7);
        const double x = (pull - knee) / (1.0 - knee);
        return atKnee + (1.0 - atKnee) * x;
    }

    // Driven wheels and car are separate, joined by tyre grip, so the wheels can spin or lock.
    void stepCar(double drive) {
        const double m = spec.mass, mw = m * 0.05;
        slip = (wheel - vel) / std::max(1.5, std::max(wheel, vel));
        tyreF = m * 9.81 * spec.grip * std::sin(1.5 * std::atan(8.5 * slip));
        const double brakeForce = brakeCurve(brake);          // v4: curved brake force from pedal pull
        double brakeUse = brakeForce;
        const double gripMax = m * 9.81 * spec.grip;
        // Brakes are strong enough that a full pedal asks for ~20% more than the tyres can hold, on every car
        // (slicks included), so full braking reaches wheel-lock territory and ABS steps in.
        const double brakeK = std::max(std::min(9.0, spec.grip * 10.5), 1.20 * 9.81 * spec.grip);
        hand = travel(hand, handbrakeOn ? 1.0 : 0.0, 0.06, 0.10);
        // ---- anti-lock brakes on the foot brake only: when hard braking would lock the wheels,
        // release and re-apply the pressure about 11 times a second, so the wheels keep turning and grip.
        absActive = false;
        if (absOn && brakeForce > 0.45 && vel > 4.0 && hand < 0.05 && !spec.propeller) {
            const double demand = brakeForce * brakeK * m;
            // Lock territory: the pedal asks for more than the tyres hold, or the wheels are already slipping.
            if (!absReleased && (demand > gripMax * 1.0 || slip < -0.12)) { absReleased = true; absTimer = 0; absPhase = 0; absDump = false; }
            if (absReleased) {
                absTimer += DT;
                // Release when a wheel starts to lock, re-apply once it is rolling again: rapid cycling.
                absPhase += DT * 14.0;                                   // ~14 release/re-apply cycles a second
                const double cyc = absPhase - std::floor(absPhase);
                absDump = cyc < 0.42;
                brakeUse = absDump ? brakeForce * 0.15 : brakeForce;    // released, then re-applied
                absActive = true;
                if (brakeForce < 0.45 || vel <= 4.0) { absReleased = false; absDump = false; }
            }
        } else absReleased = false;
        double stop = brakeUse * brakeK * m;
        brakeApplied = brakeUse;   // what the display shows: curved brake force, dipping when ABS releases
        // v4: each time ABS puts the pressure back on, the tyres bite and give a short chirp.
        if (absActive && absDumpWas && !absDump) { chEnv = 1.0; chT = 0; }
        absDumpWas = absActive && absDump;
        // Brake force beyond what the tyres can take goes into locking them instead of slowing the car.
        double excess = 0;
        if (!spec.propeller && stop > gripMax) { excess = stop - gripMax; stop = gripMax + 0.15 * excess; }
        double dragK = 0, rollF = 0.12 * m;
        if (rv.real) {                                   // v6: real aerodynamic drag and rolling resistance
            dragK = 0.5 * 1.225 * rv.cda;
            rollF = rv.crr * m * 9.81;
        } else {
            const double top = spec.vmax / 3.6;
            dragK = peakTorque * 0.85 * gTop / (top * top);
        }
        const double before = vel;
        wheel += DT / mw * (drive - tyreF - (0.35 * stop + 0.9 * excess) * clampd(wheel * 8, 0, 1));
        vel   += DT / m * (tyreF - 0.65 * stop * clampd(vel * 8, 0, 1) - rollF * clampd(vel * 4, 0, 1) - dragK * vel * vel);
        if (hand > 0.001) {                                                  // e-brake clamps the driven wheels to a stop
            const double cap = hand * peakTorque * 9.0 * ratio(std::max(1, gear)) ;
            const double dw = wheel * mw / DT;
            wheel -= DT / mw * clampd(dw, -cap, cap) * (wheel > 0 ? 1 : 0);
            if (wheel < 0.05 && vel < 0.3) wheel = 0;
        }
        if (wheel < 0) wheel = 0;
        if (vel < 0) vel = 0;
        dist += vel * DT;
        accel += ((vel - before) / DT - accel) * DT * 12;                  // smoothed for the g-meter
    }

    // ---- valve train, block, starter, gears -----------------------------------------------
    void valveTicks(Cylinder& c, double a) {
        const double prev = c.lastPh < 0 ? c.lastPh + 720 : c.lastPh;
        if (spec.kind != Kind::FourStroke) return;
        const double n = 0.25 + rpm() / spec.redline;
        if (prev < spec.ivc && a >= spec.ivc) tick += n * n * (0.7 + 0.5 * rng.uni());
        if (prev < spec.evc && a >= spec.evc && prev > 90) tick += n * n * (0.5 + 0.5 * rng.uni());
    }
    void stepMechanical(double knock, double& mech) {
        const double k = knockHp.hp(knock) * 2.2e-4;
        clunk -= clunk * DT * 420;
        const double ex = k + tickLp.lp(tick * (0.6 + rng.bi())) * 2.0 + clunk * (0.7 + 0.6 * rng.bi());
        tick -= tick * DT * 2600;
        double y = res[0].run(ex) * 1.2 + res[1].run(ex) + res[2].run(ex) * 0.8;
        mech = mechLp.lp(y) * gMech * spec.mechLevel;
        if (muteExtras) return;

        if (starter > 0 && !spec.flap) {                                    // starter motor pinion whine
            phStart += omega * 11.5 * DT; if (phStart > 2 * PI) phStart -= 2 * PI;
            const double s = std::sin(phStart * 1.0) + 0.6 * std::sin(phStart * 2 + 0.4) + 0.35 * std::sin(phStart * 5) + 0.25 * rng.bi();
            mech += s * 0.05 * clampd(omega / 20, 0, 1);
        }
        if (spec.gearWhine > 0 && gear > 0 && !spec.propeller) {            // straight-cut gears
            phGear += wheel * gTop * (1.6 + 0.12 * gear) * 7.0 * DT;
            if (phGear > 2 * PI) phGear -= 2 * PI * std::floor(phGear / (2 * PI));
            const double l = 0.3 + clampd(std::fabs(shaftT) / peakTorque, 0, 1);
            mech += (std::sin(phGear) + 0.4 * std::sin(2 * phGear)) * spec.gearWhine * l * 0.05 * clampd(vel / 25, 0, 1);
        }
    }
    double roadSound() {
        if (muteExtras || spec.propeller) return 0;
        const double n = rng.bi(), sp = vel / 40;
        double y = roadLp.lp(n) * 3.0 * std::min(1.5, sp) + windHp.hp(windLp.lp(n)) * 0.95 * sp * sp;
        // Tyres past their grip: scrub plus a wavering squeal.
        const double over = clampd((std::fabs(slip) - 0.16) * 4, 0, 1) * clampd(std::fabs(wheel - vel) / 2.0, 0, 1);
        sqEnv += (over - sqEnv) * DT * (over > sqEnv ? 25 : 12);
        if (sqEnv > 0.002) {
            if (dirtTyres) y += sqEnv * (dirtBp.run(n) * 7.0 + scrubLp.lp(n) * 2.2 + roadLp.lp(n) * 3.0);   // dirt scrub, no bright squeal
            else y += sqEnv * ((sq1.run(n) * 17.0 + sq2.run(n) * 9.0) * spec.squeal + scrubLp.lp(n) * 1.3);
        }
        // Locked, sliding tyres on rubber: a bright screech. Strongest with the e-brake, also when the
        // foot brake locks the wheels (ABS off, or before ABS catches). Fades as the car slows.
        const double slide = clampd((-slip - 0.25) / 0.5, 0, 1) * clampd((vel - 1.5) / 8.0, 0, 1) * clampd(vel / 12.0, 0, 1);
        const double want = slide * (hand > 0.05 ? 1.0 : (brake > 0.3 ? 0.8 : 0.0));
        scEnv += (want - scEnv) * DT * (want > scEnv ? 60 : 10);
        if (scEnv > 0.002) {
            scPh += DT * (5.5 + 3.0 * slide); scPh -= std::floor(scPh);
            const double wobble = 1 + 0.35 * std::sin(2 * PI * scPh);
            const double rubber = std::max(spec.squeal, 0.35);
            if (dirtTyres) y += scEnv * (dirtBp.run(n) * 8.0 + scrubLp.lp(n) * 2.5 + roadLp.lp(n) * 4.0);   // locked wheels on dirt: scrub
            else y += scEnv * rubber * wobble * (sc1.run(n) * 22.0 + sc2.run(n) * 9.0 + scrubLp.lp(n) * 1.2);
        }
        // v4: ABS tire chirp. A short, bright squeak each time ABS re-applies the brakes and the tyres
        // bite, ~14 a second: "chirp chirp chirp chirp". Uses the same kind of resonant tyre noise as the
        // screech, pitched a little higher, with a fast attack and a ~25 ms decay. Fades as the car slows.
        chEnv *= std::exp(-DT / 0.022);
        if (!absActive) chEnv *= std::exp(-DT / 0.010);
        if (chEnv > 0.002 && !muteExtras) {
            chT += DT;
            const double atk = clampd(chT / 0.003, 0, 1);
            const double slow = clampd((vel - 3.0) / 10.0, 0.35, 1.0);
            const double rubber = std::max(spec.squeal, 0.45);
            if (dirtTyres) y += chEnv * atk * slow * (dirtBp.run(n) * 6.0 + scrubLp.lp(n) * 2.0);
            else y += chEnv * atk * slow * (0.55 + 0.45 * rubber) * (ch1.run(n) * 30.0 + ch2.run(n) * 16.0 + scrubLp.lp(n) * 0.8);
        }
        return y;
    }

    // ---- turbo, blow-off valve, supercharger, propeller ----------------------------------------
    double blowerSound() {
        if (muteExtras || spec.blown == Blown::None) return 0;
        wob += 0.0006 * (rng.bi() - wob);
        double y = 0;
        if (spec.blown == Blown::Turbo) {
            const double rps = (250 + 2150 * turbo) / std::sqrt(spec.spool);      // turbo shaft speed
            phTurbo += rps * (1 + 0.05 * wob) * DT; phTurbo -= std::floor(phTurbo);
            const double lvl = std::pow(turbo, 1.6) * (0.35 + 0.65 * thr);
            // parts v2: louder whistle and rush, plus a breathy spool tone that follows the shaft speed
            y += (std::sin(2 * PI * phTurbo) * 0.55 + 0.30 * std::sin(4 * PI * phTurbo)) * lvl * 0.20 * spec.whistle;
            y += whLp.lp(rng.bi()) * lvl * turbo * 0.11 * spec.whistle;            // compressor rush
            spoolWh += (turbo - spoolWh) * DT * 3;
            if (wgOn) {
                // wastegate chatter: exhaust hiss chopped by the valve fluttering on its seat
                if (wgVent > 0.003) {
                    wgChatPh += wgChatRate * (0.8 + 0.5 * wgVent) * DT; wgChatPh -= std::floor(wgChatPh);
                    const double gate = 0.25 + 0.75 * std::exp(-wgChatPh * 4.0);
                    const double nz = rng.bi();
                    double w = wgBp1.run(nz) * 1.6 + wgBp2.run(nz) * 1.1 + wgMetal.run(nz) * 2.2;
                    y += w * gate * wgVent * 0.55;
                }
            }
            if (bovT > 0) {
                bovT -= DT;
                double nz = bovLp.lp(rng.bi()); nz = bovHp.hp(nz);
                if (spec.bov == Valve::BlowOff) {
                    const double t = 0.55 - bovT;
                    y += nz * bovAmp * std::exp(-t * 8.5) * (1 - std::exp(-t * 220)) * 1.9;   // parts v2: was 0.95
                } else {                                                            // compressor surge: "stu-tu-tu"
                    const double t = 0.95 - bovT;
                    bovPhase += (27 - 15 * t) * DT; bovPhase -= std::floor(bovPhase);
                    const double chop = std::exp(-bovPhase * 5.5) * (1 - std::exp(-bovPhase * 60));
                    y += nz * bovAmp * chop * std::exp(-t * 2.6) * 2.8;   // parts v2: was 1.5
                    y += std::sin(2 * PI * phTurbo * 0.5) * chop * bovAmp * std::exp(-t * 3) * 0.10;
                }
            }
        } else {
            // Meshing rotors: pitch locked to the crank, loudness follows boost.
            phBlower += omega / (2 * PI) * 2.15 * 6 * (1 + 0.004 * wob) * DT; phBlower -= std::floor(phBlower);
            const double p = 2 * PI * phBlower;
            const double boostN = clampd(boost / (spec.boostBar * 1e5), 0, 1.3);
            const double lvl = (0.10 + 0.9 * boostN) * clampd(rpm() / spec.redline * 1.5, 0, 1);
            if (spec.whistle < 1.0) {       // aircraft blowers keep their original, quieter sound
                y += (std::sin(p) + 0.55 * std::sin(2 * p + 0.7) + 0.32 * std::sin(3 * p + 1.9) + 0.15 * std::sin(4 * p)) * lvl * 0.13 * spec.whistle;
                return y;
            }
            // Twin-screw / Roots car blower, like a Hellcat's.
            // 1. The timing gears and drive gears mesh once per tooth: a train of short contacts,
            //    so the sound is a harmonic stack, not a pure tone.
            const double crankRps = omega / (2 * PI);
            const double meshHz = crankRps * 2.34 * 12.0;                 // gear mesh order: 2.34:1 drive, ~3 kHz near redline
            phMesh += meshHz * (1 + 0.003 * wob) * DT;
            if (phMesh >= 1) { phMesh -= std::floor(phMesh); meshEnv += 1.0 + 0.25 * wob; }
            meshEnv -= meshEnv * std::min(1.0, DT * meshHz * 3.0);
            // tooth contact is sharper under load, when the gears push harder
            const double contact = (meshEnv - 0.33) * (0.6 + 0.6 * boostN);
            // 2. Rotor lobes passing the outlet: the lower "blower" tone under the whine, and it
            //    modulates the whine so it growls rather than sitting still.
            phLobe += crankRps * 2.34 * 4.0 * DT; phLobe -= std::floor(phLobe);
            const double lobe = std::sin(2 * PI * phLobe);
            // 3. The case and inlet duct ring at a few kHz: as rpm climbs the mesh and its
            //    harmonics sweep up into those resonances and the whine turns into a scream.
            const double ring = scR1.run(contact) * 1.0 + scR2.run(contact) * 0.85 + scR3.run(contact) * 0.55;
            const double n = clampd(rpm() / spec.redline, 0, 1.1);
            // Loudness: almost nothing off boost (bypass open), strong under boost, rising with rpm.
            const double whine = std::pow(n, 1.2) * (0.06 + 1.25 * std::pow(boostN, 0.8));
            y += (std::sin(p) + 0.45 * std::sin(2 * p + 0.7)) * lvl * 0.06 * spec.whistle;    // rotor body, quieter than before
            y += ring * (1 + 0.22 * lobe) * whine * 1.5 * spec.whistle;
            y += contact * whine * 0.05 * spec.whistle;
            y += scAir.run(scNoise.bi()) * whine * boostN * 0.025 * spec.whistle;                 // air rushing through the rotors
        }
        return y;
    }
    double propSound() {
        if (muteExtras) return 0;
        const double n = rpm() / spec.redline;
        phProp += omega / (2 * PI) * spec.propGear * spec.propBlades * DT;
        if (phProp >= 1) { phProp -= std::floor(phProp); wob = 0.18 * rng.bi(); }
        const double w = 0.11 - 0.05 * clampd(n, 0, 1);                              // sharper near sonic tips
        const double x = (phProp - 0.5) / w, bump = -x * std::exp(-0.5 * x * x);
        const double swish = propHp.hp(propLp.lp(rng.bi())) * (0.35 + 1.4 * std::exp(-0.5 * x * x));
        return (bump * (1 + wob) + swish * 1.6) * std::pow(clampd(n, 0, 1.1), 2.1) * spec.propLevel * 1.3;
    }
};

// =============================================================================
//  5. THE ENGINES       (add your own at the end of the list)
// =============================================================================

// Evenly or unevenly spaced firing: angles in crank degrees, one bank index per cylinder.
static std::vector<CylSpec> layout(const std::vector<double>& deg, const std::vector<int>& bank,
                                   const std::vector<double>& headerLen) {
    std::vector<CylSpec> v;
    for (size_t i = 0; i < deg.size(); ++i)
        v.push_back({deg[i], bank[i % bank.size()], headerLen[i % headerLen.size()], -1});
    return v;
}
static std::vector<double> even(int n, double cycle = 720) {
    std::vector<double> d;
    for (int i = 0; i < n; ++i) d.push_back(i * cycle / n);
    return d;
}

static std::vector<EngineSpec> makeEngines() {
    std::vector<EngineSpec> list;
    auto add = [&](const std::string& name, const std::string& blurb, const std::function<void(EngineSpec&)>& f) {
        EngineSpec s; s.name = name; s.blurb = blurb; f(s); list.push_back(s);
    };

    add("Muscle V8", "6.2 L cross-plane, X-pipe, street mufflers", [](EngineSpec& s) {
        // Firing order 1-8-4-3-6-5-7-2: each bank fires unevenly, and that is the burble.
        s.cyl = layout(even(8), {0, 1, 1, 0, 1, 0, 0, 1}, {0.62, 0.78, 0.55, 0.85, 0.70, 0.60, 0.90, 0.66});
        s.litres = 6.2; s.boreStroke = 1.12; s.idle = 680; s.redline = 6600; s.inertia = 0.38;
        s.evo = 118; s.evc = 384; s.ivo = 338; s.ivc = 598; s.burnVar = 0.05;
        s.headerDia = 0.046;
        s.exhaust = {{1.3, 0.070, 8000, 0.97}, {0.9, 0.068, 7000, 0.97}, {0.50, 0.150, 2600, 0.93}, {0.75, 0.066, 7000, 0.97}};
        s.crossAfter = 0; s.crossMix = 0.45; s.crackle = 0.35; s.steep = 0.9;
        s.mass = 1700; s.vmax = 285; s.gears = 6; s.inLevel = 0.30;
        s.grip = 0.80;
        s.exh = Exh::Street;
    });

    add("Supercharged V8", "6.6 L drag car, open headers, Roots blower", [](EngineSpec& s) {
        s.cyl = layout(even(8), {0, 1, 1, 0, 1, 0, 0, 1}, {0.75, 0.80, 0.70, 0.85, 0.78, 0.72, 0.88, 0.76});
        s.litres = 6.6; s.boreStroke = 1.15; s.compression = 8.8; s.idle = 950; s.redline = 7200; s.inertia = 0.42;
        s.evo = 108; s.evc = 392; s.ivo = 328; s.ivc = 604; s.burnVar = 0.09;
        s.headerDia = 0.052;
        s.exhaust = {{0.45, 0.089, 12000, 0.99}, {0.35, 0.089, 12000, 0.99}};
        s.steep = 1.25; s.exNoise = 1.3; s.crackle = 0.55;
        s.blown = Blown::Roots; s.boostBar = 0.8; s.inLevel = 0.5; s.whistle = 1.3;
        s.mass = 1450; s.vmax = 300; s.gears = 4; s.spread = 2.9; s.shiftTime = 0.16;
        s.grip = 1.30;                             // drag slicks
        s.exh = Exh::OpenHeader;
    });

    add("Flat-plane V8", "4.5 L exotic, 9000 rpm scream", [](EngineSpec& s) {
        s.cyl = layout(even(8), {0, 1}, {0.620, 0.624, 0.628, 0.618, 0.622, 0.630, 0.625, 0.619});
        s.litres = 4.5; s.boreStroke = 1.16; s.compression = 12.3; s.idle = 950; s.redline = 9000; s.inertia = 0.17;
        s.breath = 1.2; s.evo = 122; s.evc = 380; s.ivo = 340; s.ivc = 600;
        s.headerDia = 0.044;
        s.exhaust = {{0.85, 0.064, 11000, 0.98}, {0.30, 0.115, 5500, 0.95}, {0.45, 0.058, 11000, 0.98}};
        s.crossAfter = 0; s.crossMix = 0.25; s.steep = 1.15; s.crackle = 0.45;
        s.runnerLen = 0.24; s.inLevel = 0.42; s.mass = 1450; s.vmax = 325; s.gears = 7; s.shiftTime = 0.08;
        s.grip = 0.95; s.pedalTime = 0.16;
        s.exh = Exh::Straight;
    });

    add("Exotic V10", "5.2 L, even-firing, two five-cylinder banks", [](EngineSpec& s) {
        s.cyl = layout(even(10), {0, 1}, {0.600, 0.606, 0.612, 0.597, 0.609, 0.603, 0.598, 0.614, 0.607, 0.601});
        s.litres = 5.2; s.boreStroke = 0.91; s.compression = 12.5; s.idle = 900; s.redline = 8700; s.inertia = 0.19;
        s.breath = 1.2; s.evo = 122; s.evc = 380; s.ivo = 342; s.ivc = 600;
        s.headerDia = 0.042;
        s.exhaust = {{1.0, 0.066, 10000, 0.98}, {0.35, 0.125, 4500, 0.94}, {0.5, 0.060, 10000, 0.98}};
        s.crossAfter = 0; s.crossMix = 0.35; s.steep = 1.1; s.crackle = 0.6;
        s.inLevel = 0.42; s.mass = 1500; s.vmax = 325; s.gears = 7; s.shiftTime = 0.08;
        s.grip = 1.15; s.pedalTime = 0.16;           // all-wheel drive
        s.exh = Exh::Straight;
    });

    add("Grand Tourer V12", "6.5 L, silky, six cylinders per side", [](EngineSpec& s) {
        s.cyl = layout(even(12), {0, 1}, {0.575, 0.580, 0.586, 0.572, 0.588, 0.581, 0.577, 0.585, 0.583, 0.574, 0.590, 0.579});
        s.litres = 6.5; s.boreStroke = 1.2; s.compression = 12; s.idle = 850; s.redline = 8500; s.inertia = 0.24;
        s.breath = 1.15; s.evo = 124; s.evc = 378; s.ivo = 344; s.ivc = 596;
        s.headerDia = 0.042;
        s.exhaust = {{1.1, 0.066, 10000, 0.98}, {0.40, 0.130, 4500, 0.94}, {0.55, 0.060, 10000, 0.98}};
        s.crossAfter = 0; s.crossMix = 0.2; s.steep = 1.1; s.crackle = 0.4;
        s.inLevel = 0.45; s.mass = 1600; s.vmax = 340; s.gears = 7; s.shiftTime = 0.10;
        s.grip = 0.95; s.pedalTime = 0.17;
        s.exh = Exh::Street;
    });

    add("Grand Prix V10", "3.0 L race engine, 18,500 rpm", [](EngineSpec& s) {
        s.cyl = layout(even(10), {0, 1}, {0.420, 0.421, 0.422, 0.419, 0.420, 0.422, 0.421, 0.419, 0.422, 0.420});
        s.litres = 3.0; s.boreStroke = 2.3; s.compression = 13; s.rodRatio = 2.6; s.idle = 4200; s.redline = 18500; s.inertia = 0.036;
        s.breath = 1.35; s.evo = 112; s.evc = 396; s.ivo = 324; s.ivc = 612; s.burnVar = 0.05; s.burnDur = 60; s.friction = 1.7;
        s.headerDia = 0.050;
        s.exhaust = {{0.22, 0.074, 18000, 0.99}, {0.18, 0.078, 18000, 0.99}};
        s.steep = 1.4; s.exNoise = 0.8; s.crackle = 0.5; s.runnerLen = 0.13; s.plenum = 9; s.ductLen = 0.25;
        s.inLevel = 0.40; s.mechLevel = 0.14; s.gearWhine = 0.9; s.mass = 620; s.vmax = 350; s.gears = 7; s.spread = 3.1; s.shiftTime = 0.045;
        s.block = {{1400, 2900, 5200}};
        s.grip = 1.60; s.pedalTime = 0.12;
        s.exh = Exh::OpenHeader;
    });

    add("Air-cooled Flat-six", "3.6 L sports car, raspy, fan and valve clatter", [](EngineSpec& s) {
        s.cyl = layout(even(6), {0, 1}, {0.40, 0.44, 0.52, 0.42, 0.47, 0.50});
        s.litres = 3.6; s.boreStroke = 1.31; s.compression = 11.3; s.idle = 850; s.redline = 7600; s.inertia = 0.15;
        s.evo = 122; s.evc = 380; s.ivo = 342; s.ivc = 596; s.burnVar = 0.045;
        s.headerDia = 0.044;
        s.exhaust = {{0.55, 0.060, 9000, 0.97}, {0.32, 0.130, 3600, 0.93}, {0.35, 0.062, 9000, 0.97}};
        s.crossAfter = 1; s.crossMix = 0.6; s.steep = 1.1; s.crackle = 0.4;
        s.inLevel = 0.45; s.mechLevel = 0.30; s.mass = 1370; s.vmax = 300; s.gears = 6; s.shiftTime = 0.18;
        s.block = {{1100, 2400, 4300}};
        s.grip = 1.00;                             // engine over the driven wheels
        s.exh = Exh::Glasspack;
    });

    add("Turbo Straight-six", "3.0 L big single turbo, blow-off valve", [](EngineSpec& s) {
        s.cyl = layout(even(6), {0}, {0.45, 0.42, 0.50, 0.44, 0.52, 0.47});
        s.litres = 3.0; s.boreStroke = 1.0; s.compression = 8.8; s.idle = 820; s.redline = 7800; s.inertia = 0.2;
        s.headerDia = 0.044;
        s.exhaust = {{0.18, 0.055, 3500, 0.82}, {1.8, 0.089, 7000, 0.97}, {0.45, 0.170, 3000, 0.94}, {0.55, 0.089, 8000, 0.97}};
        s.steep = 1.0; s.crackle = 0.7; s.exNoise = 1.2;
        s.blown = Blown::Turbo; s.boostBar = 1.4; s.spool = 1.35; s.bov = Valve::BlowOff; s.whistle = 1.2;
        s.inLevel = 0.40; s.mass = 1550; s.vmax = 300; s.gears = 6;
        s.grip = 0.85;
        s.exh = Exh::Turbo;
    });

    add("Rally Five-cylinder", "2.2 L turbo, offbeat warble, flutter, bangs", [](EngineSpec& s) {
        s.cyl = layout(even(5), {0}, {0.40, 0.52, 0.46, 0.58, 0.43});
        s.litres = 2.2; s.boreStroke = 0.94; s.compression = 8.0; s.idle = 1050; s.redline = 8000; s.inertia = 0.11;
        s.evo = 116; s.evc = 386; s.ivo = 334; s.ivc = 600; s.burnVar = 0.07;
        s.headerDia = 0.044;
        s.exhaust = {{0.16, 0.055, 5000, 0.86}, {1.7, 0.080, 10000, 0.98}, {0.5, 0.076, 10000, 0.98}};
        s.steep = 1.25; s.crackle = 1.0; s.exNoise = 1.2;
        s.blown = Blown::Turbo; s.boostBar = 1.5; s.spool = 1.2; s.bov = Valve::Flutter; s.whistle = 1.2;
        s.inLevel = 0.45; s.gearWhine = 0.7; s.mass = 1150; s.vmax = 220; s.gears = 6; s.spread = 3.6; s.shiftTime = 0.12;
        s.grip = 0.95; s.squeal = 0.2; s.pedalTime = 0.14;
        s.exh = Exh::Turbo;
    });

    add("Hot Hatch Four", "2.0 L naturally aspirated, 8400 rpm", [](EngineSpec& s) {
        s.cyl = layout(even(4), {0}, {0.60, 0.64, 0.62, 0.66});
        s.litres = 2.0; s.boreStroke = 1.0; s.compression = 11.5; s.idle = 850; s.redline = 8400; s.inertia = 0.105;
        s.breath = 1.15; s.evo = 124; s.evc = 378; s.ivo = 344; s.ivc = 598;
        s.headerDia = 0.042;
        s.exhaust = {{1.9, 0.060, 8000, 0.97}, {0.45, 0.150, 3000, 0.93}, {0.40, 0.056, 8000, 0.97}};
        s.steep = 1.0; s.crackle = 0.3; s.inLevel = 0.60; s.mass = 1250; s.vmax = 235; s.gears = 6;
        s.grip = 0.65;                             // front-wheel drive
        s.exh = Exh::Stock;
    });

    add("Boxer Four Turbo", "2.5 L, unequal headers, that off-beat rumble", [](EngineSpec& s) {
        // One side's pulses travel almost a metre further before they reach the collector.
        s.cyl = layout(even(4), {0}, {0.50, 0.58, 1.35, 1.48});
        s.litres = 2.5; s.boreStroke = 1.26; s.compression = 8.4; s.idle = 780; s.redline = 6900; s.inertia = 0.165;
        s.burnVar = 0.06; s.headerDia = 0.044;
        s.exhaust = {{0.22, 0.055, 3500, 0.88}, {1.9, 0.076, 6500, 0.97}, {0.45, 0.165, 2600, 0.94}, {0.45, 0.076, 7000, 0.97}};
        s.steep = 0.9; s.crackle = 0.6;
        s.blown = Blown::Turbo; s.boostBar = 1.0; s.spool = 0.9; s.bov = Valve::BlowOff;
        s.inLevel = 0.32; s.mass = 1450; s.vmax = 250; s.gears = 6;
        s.grip = 1.05;                             // all-wheel drive
        s.exh = Exh::Turbo;
    });

    add("Twin-rotor Rotary", "1.3 L peripheral port, brapping idle", [](EngineSpec& s) {
        s.kind = Kind::Rotary;
        // Two rotors, three faces each. All faces of a rotor share one exhaust port.
        for (int r = 0; r < 2; ++r) for (int f = 0; f < 3; ++f)
            s.cyl.push_back({r * 180.0 + f * 360.0, 0, r ? 0.62 : 0.56, r});
        std::sort(s.cyl.begin(), s.cyl.end(), [](const CylSpec& a, const CylSpec& b) { return a.header < b.header; });
        s.litres = 1.3; s.compression = 9.4; s.idle = 1150; s.redline = 9200; s.inertia = 0.082; s.breath = 1.1;
        s.evo = 112; s.evc = 380; s.ivo = 338; s.ivc = 592; s.burnVar = 0.08; s.burnDur = 66;
        s.headerDia = 0.050;
        s.exhaust = {{1.7, 0.070, 11000, 0.98}, {0.35, 0.120, 6000, 0.95}, {0.35, 0.070, 11000, 0.98}};
        s.steep = 1.4; s.crackle = 0.8; s.exNoise = 1.2; s.inLevel = 0.45; s.mechLevel = 0.08;
        s.mass = 1200; s.vmax = 260; s.gears = 5; s.spread = 3.6;
        s.grip = 0.85; s.pedalTime = 0.16;
        s.exh = Exh::Straight;
    });

    add("Cruiser V-twin", "1.8 L, 45 degree, uneven potato-potato beat", [](EngineSpec& s) {
        // A shared crankpin gives firing gaps of 315 and 405 degrees.
        s.cyl = layout({0, 315}, {0, 0}, {0.45, 0.62});
        s.litres = 1.8; s.boreStroke = 0.9; s.compression = 9.6; s.idle = 780; s.redline = 5600; s.inertia = 0.18;
        s.evo = 116; s.evc = 388; s.ivo = 332; s.ivc = 604; s.burnVar = 0.09;
        s.headerDia = 0.046;
        s.exhaust = {{0.50, 0.050, 12000, 0.98}, {0.45, 0.070, 9000, 0.96}, {0.08, 0.054, 12000, 0.99}};
        s.steep = 1.4; s.exNoise = 1.5; s.crackle = 0.35; s.inLevel = 0.35; s.mechLevel = 0.22;
        s.runnerLen = 0.16; s.plenum = 0.7; s.mass = 400; s.vmax = 185; s.gears = 6; s.spread = 3.3;
        s.block = {{700, 1500, 3100}};
        s.grip = 0.85; s.squeal = 0.7;
        s.exh = Exh::Glasspack;
    });

    add("Superbike Four", "1.0 L, 14,000 rpm, race can", [](EngineSpec& s) {
        s.cyl = layout(even(4), {0}, {0.480, 0.484, 0.478, 0.486});
        s.litres = 1.0; s.boreStroke = 1.55; s.compression = 13; s.rodRatio = 2.0; s.idle = 1300; s.redline = 14000; s.inertia = 0.023;
        s.breath = 1.3; s.evo = 118; s.evc = 386; s.ivo = 334; s.ivc = 606; s.friction = 1.4;
        s.headerDia = 0.036;
        s.exhaust = {{0.70, 0.052, 13000, 0.98}, {0.30, 0.085, 6500, 0.95}, {0.08, 0.052, 13000, 0.99}};
        s.steep = 1.25; s.crackle = 0.6; s.runnerLen = 0.15; s.plenum = 2.2; s.ductLen = 0.3;
        s.inLevel = 0.55; s.mass = 270; s.vmax = 299; s.gears = 6; s.spread = 2.6; s.shiftTime = 0.055;
        s.block = {{1300, 2700, 4800}};
        s.grip = 1.00; s.squeal = 0.7; s.pedalTime = 0.13;
        s.exh = Exh::Glasspack;
    });

    add("Two-stroke Dirt Bike", "200 cc single with an expansion chamber", [](EngineSpec& s) {
        s.kind = Kind::TwoStroke;
        s.cyl = layout({0}, {0}, {0.18});
        s.litres = 0.20; s.friction = 1.5; s.boreStroke = 0.92; s.compression = 8.5; s.idle = 1700; s.redline = 9200; s.inertia = 0.011;
        s.breath = 1.6; s.evo = 86; s.ivo = 116; s.burnVar = 0.10; s.burnDur = 46;
        s.headerDia = 0.040;
        // header, diffuser, belly, baffle cone, stinger, silencer
        s.exhaust = {{0.20, 0.052, 12000, 0.99}, {0.16, 0.078, 12000, 0.99}, {0.22, 0.110, 12000, 0.99},
                     {0.10, 0.060, 12000, 0.99}, {0.22, 0.026, 12000, 0.98}, {0.24, 0.036, 6500, 0.95}};
        s.steep = 1.2; s.crackle = 0.25; s.runnerLen = 0.12; s.plenum = 0.6; s.ductLen = 0.25;
        s.inLevel = 0.40; s.mechLevel = 0.20; s.mass = 180; s.vmax = 125; s.gears = 5; s.spread = 2.7; s.shiftTime = 0.09;
        s.block = {{1300, 2800, 5000}};
        s.grip = 0.60; s.squeal = 0; s.pedalTime = 0.12;
        s.exh = Exh::Expansion;
    });

    add("Semi-truck Diesel", "13 L turbo six, clatter and whistle", [](EngineSpec& s) {
        s.diesel = true;
        s.cyl = layout(even(6), {0}, {0.40, 0.45, 0.50, 0.42, 0.48, 0.52});
        s.litres = 13; s.boreStroke = 0.81; s.compression = 16.5; s.idle = 600; s.redline = 2150; s.inertia = 3.4;
        s.evo = 126; s.evc = 372; s.ivo = 348; s.ivc = 580; s.burnVar = 0.05; s.friction = 1.3;
        s.headerDia = 0.055;
        s.exhaust = {{0.25, 0.080, 2600, 0.85}, {2.2, 0.127, 5000, 0.97}, {0.9, 0.260, 2200, 0.93}, {1.6, 0.127, 5000, 0.97}};
        s.steep = 0.8; s.blown = Blown::Turbo; s.boostBar = 1.9; s.spool = 1.9; s.whistle = 1.8; s.plenum = 12;
        s.inLevel = 0.30; s.mechLevel = 0.62; s.mass = 17000; s.vmax = 105; s.gears = 9; s.spread = 7.5; s.shiftTime = 0.45;
        s.block = {{620, 1450, 2700}};
        s.grip = 0.35; s.pedalTime = 0.30;
        s.exh = Exh::Stock;
    });

    add("Radial Aircraft", "30 L nine-cylinder and a big propeller", [](EngineSpec& s) {
        // Fires every second cylinder around the circle: 1-3-5-7-9-2-4-6-8.
        s.cyl = layout(even(9), {0}, {0.35, 0.48, 0.62, 0.75, 0.90, 0.42, 0.55, 0.70, 0.82});
        s.litres = 30; s.boreStroke = 0.89; s.compression = 6.7; s.idle = 520; s.redline = 2400; s.inertia = 11;
        s.evo = 112; s.evc = 390; s.ivo = 338; s.ivc = 600; s.burnVar = 0.13;
        s.headerDia = 0.072;
        s.exhaust = {{0.60, 0.120, 9000, 0.98}, {0.40, 0.120, 9000, 0.98}};
        s.steep = 1.1; s.crackle = 0.3; s.exNoise = 0.7; s.airHz = 3200; s.plenum = 14; s.runnerLen = 0.6;
        s.inLevel = 0.2; s.mechLevel = 0.22; s.propeller = true; s.propGear = 0.5625; s.propBlades = 3; s.propLevel = 0.75;
        s.block = {{520, 1200, 2400}};
        s.pedalTime = 0.9;                            // a big lever, moved with care
        s.exh = Exh::Stack;
    });

    add("Fighter-plane V12", "27 L supercharged, twelve open stub exhausts", [](EngineSpec& s) {
        // Every cylinder exhales through its own short stack: twelve separate "banks".
        s.cyl = layout(even(12), {0, 11, 4, 7, 2, 9, 5, 6, 1, 10, 3, 8}, {0.16});
        s.litres = 27; s.boreStroke = 0.9; s.compression = 6.0; s.idle = 600; s.redline = 3000; s.inertia = 8;
        s.evo = 114; s.evc = 384; s.ivo = 340; s.ivc = 598; s.burnVar = 0.10;
        s.headerDia = 0.062;
        s.exhaust = {{0.16, 0.066, 14000, 0.99}};
        s.steep = 1.3; s.crackle = 0.35; s.exNoise = 0.35; s.airHz = 1600; s.plenum = 14; s.runnerLen = 0.4;
        s.blown = Blown::Roots; s.boostBar = 0.6; s.whistle = 0.35;
        s.inLevel = 0.25; s.mechLevel = 0.20; s.propeller = true; s.propGear = 0.477; s.propBlades = 4; s.propLevel = 0.5;
        s.block = {{600, 1300, 2600}};
        s.pedalTime = 0.8;
        s.exh = Exh::Stack;
    });

    add("Fart Engine", "100 cc natural gas single, one loose valve, no muffler", [](EngineSpec& s) {
        s.kind = Kind::TwoStroke;
        s.cyl = layout({0}, {0}, {0.05});
        s.litres = 0.10; s.compression = 7; s.idle = 1500; s.redline = 8000; s.inertia = 0.006; s.friction = 1.5;
        s.breath = 1.6; s.evo = 86; s.ivo = 116; s.burnVar = 0.25; s.burnDur = 60; s.flap = true;
        s.headerDia = 0.040;
        s.exhaust = {{0.10, 0.034, 2600, 0.90}, {0.05, 0.045, 2600, 0.90}};
        s.crackle = 0.4;
        s.runnerLen = 0.12; s.plenum = 0.6; s.ductLen = 0.25; s.inLevel = 0; s.mechLevel = 0;
        s.mass = 80; s.vmax = 40; s.gears = 3; s.spread = 3.4; s.shiftTime = 0.15; s.grip = 0.70; s.squeal = 0; s.pedalTime = 0.10;
        s.exh = Exh::OpenPipe;
    });

    add("EMD 645 Diesel", "169 L two-stroke locomotive V16, 904 rpm", [](EngineSpec& s) {
        // 16-645E3C: 230.2 x 254 mm, 45 degree V, uniflow scavenged. Each cylinder fires every turn, 22.5 degrees apart.
        s.kind = Kind::TwoStroke; s.uniflow = true; s.diesel = true; s.governed = true;
        const int order[16] = {1, 8, 9, 16, 3, 6, 11, 14, 4, 5, 12, 13, 2, 7, 10, 15};
        for (int k = 0; k < 16; ++k) {            // a branch, then along the manifold to the turbine at the end (lengths estimated)
            const int along = (order[k] - 1) % 8, side = (order[k] - 1) / 8;
            s.cyl.push_back({k * 22.5, 0, 0.55 + 0.42 * along + 0.05 * side, -1});
        }
        s.litres = 169; s.boreStroke = 0.906; s.compression = 14.5; s.rodRatio = 2.3; s.idle = 318; s.redline = 904; s.inertia = 700;
        s.evo = 104; s.evc = 241; s.ivo = 135; s.burnVar = 0.045;
        s.headerDia = 0.115;
        s.exhaust = {{0.7, 0.36, 5000, 0.96}, {0.45, 0.20, 2600, 0.80}, {1.3, 0.46, 6000, 0.97}};      // collector, turbine, stack
        s.exNoise = 0.6; s.airHz = 4200; s.runnerLen = 0.18; s.plenum = 900; s.ductLen = 1.6;
        s.blown = Blown::Turbo; s.boostBar = 1.45; s.airbox = 0.36; s.spool = 1.9; s.whistle = 1.4;
        s.inLevel = 0.30; s.mechLevel = 0.40; s.vmax = 165; s.shiftTime = 0.45;
        s.block = {{310, 820, 1750}};
        s.grip = 0.30; s.squeal = 0; s.pedalTime = 0.60;
        s.exh = Exh::Turbo;
    });

    add("Cummins QSK95 Diesel", "95 L four-stroke locomotive V16, muffled", [](EngineSpec& s) {
        // 190 x 210 mm. The firing order and pipe lengths are estimates.
        s.diesel = true; s.governed = true;
        const int side[16] = {0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0};
        const int pos[16]  = {0, 3, 6, 1, 5, 2, 7, 4, 7, 4, 1, 6, 2, 5, 0, 3};
        for (int k = 0; k < 16; ++k) s.cyl.push_back({k * 45.0, 0, 0.40 + 0.16 * (pos[k] % 4) + 0.10 * side[k] + 0.22 * (pos[k] / 4), -1});
        s.litres = 95; s.boreStroke = 0.905; s.compression = 15.5; s.rodRatio = 1.9; s.idle = 600; s.redline = 1800; s.inertia = 130;
        s.evo = 126; s.evc = 372; s.ivo = 348; s.ivc = 575; s.burnVar = 0.03;
        s.headerDia = 0.085;
        s.exhaust = {{0.6, 0.26, 4000, 0.93}, {1.6, 0.36, 3000, 0.95}, {1.5, 0.95, 1100, 0.84}, {1.2, 0.42, 4000, 0.97}};   // turbines, pipe, catalyst, outlet
        s.steep = 0.6; s.exNoise = 0.35; s.airHz = 3200; s.runnerLen = 0.30; s.plenum = 260; s.ductLen = 1.2;
        s.blown = Blown::Turbo; s.boostBar = 2.5; s.spool = 1.6; s.whistle = 1.4;
        s.inLevel = 0.28; s.mechLevel = 0.40; s.vmax = 200; s.shiftTime = 0.45;
        s.block = {{520, 1250, 2500}};
        s.grip = 0.30; s.squeal = 0; s.pedalTime = 0.50;
        s.exh = Exh::Stock;
    });

    add("Cummins KTA19 Diesel", "19 L generator straight six, governed at 1800", [](EngineSpec& s) {
        // 159 x 159 mm. Generator sets run it at a constant 1800 rpm. The pipe lengths are estimates.
        s.diesel = true; s.governed = true;
        s.cyl = layout(even(6), {0}, {0.62, 0.38, 0.50, 0.34, 0.56, 0.44});
        s.litres = 18.9; s.compression = 14.5; s.idle = 700; s.redline = 1800; s.inertia = 22;
        s.evo = 126; s.evc = 372; s.ivo = 348; s.ivc = 580; s.burnVar = 0.045;
        s.headerDia = 0.060;
        s.exhaust = {{0.3, 0.090, 2600, 0.85}, {1.2, 0.150, 5000, 0.97}, {1.1, 0.400, 2000, 0.90}, {0.8, 0.150, 5000, 0.97}};
        s.steep = 0.8; s.exNoise = 0.6; s.airHz = 4200; s.plenum = 25;
        s.blown = Blown::Turbo; s.boostBar = 1.6; s.spool = 1.7; s.whistle = 1.5;
        s.inLevel = 0.30; s.mechLevel = 0.55; s.vmax = 70; s.shiftTime = 0.45;
        s.block = {{620, 1450, 2700}};
        s.grip = 0.45; s.squeal = 0.3; s.pedalTime = 0.35;
        s.exh = Exh::Stock;
    });

    for (EngineSpec& e : list) {          // v6: real mass and real gear count
        const RealVehicle v = realVehicle(e.name);
        if (v.real) { e.mass = v.mass; e.gears = v.n; }
    }
    return list;
}

// =============================================================================
//  6. MICROPHONES, SPACE AND MASTERING
// =============================================================================

enum class Mic { Outside = 0, EngineBay = 1, Cabin = 2 };
static const char* micName(int m) { return m == 0 ? "Outside" : (m == 1 ? "Engine bay" : "Cabin"); }

class Studio {
public:
    std::atomic<int> mic{0};
    std::atomic<double> volume{0.8};
    std::atomic<double> cabinBass{0};            // parts build: cabin bass boost amount for the current engine, 0..1

    Studio() {
        const double len[4] = {0.0297, 0.0371, 0.0411, 0.0437};
        for (int i = 0; i < 4; ++i) { fdn[i].init(len[i] * RATE); fl[i] = len[i] * RATE; fdLp[i].set(2600, RATE); }
        ground[0].init(400); ground[1].init(400);
        for (int c = 0; c < 2; ++c) {
            dcOut[c].set(30, RATE); boom[c].bandpass(95, 0.9, RATE); wall[c].lowpass(620, 0.6, RATE); exLp[c].lowpass(1500, 0.6, RATE);
        }
        inLp.lowpass(1500, 0.6, RATE); meLp.lowpass(1400, 0.6, RATE);
        // half-band low-pass that takes the 96 kHz simulation down to 48 kHz
        double sum = 0;
        for (int i = 0; i < TAPS; ++i) {
            double x = i - (TAPS - 1) / 2.0;
            double h = x == 0 ? 0.46 : std::sin(PI * 0.46 * x) / (PI * x);
            h *= 0.42 - 0.5 * std::cos(2 * PI * i / (TAPS - 1)) + 0.08 * std::cos(4 * PI * i / (TAPS - 1));
            fir[i] = h; sum += h;
        }
        for (double& h : fir) h /= sum;
    }

    void render(Engine& e, float* out, int frames, double fade0 = 1, double fade1 = 1) {
        const int m = mic.load();
        const double vol = volume.load();
        for (int n = 0; n < frames; ++n) {
            for (int k = 0; k < 2; ++k) {
                double a, b, c, d; e.step(a, b, c, d);
                hist[0][pos] = a; hist[1][pos] = b; hist[2][pos] = c; hist[3][pos] = d; hist[4][pos] = e.road;
                pos = (pos + 1) % TAPS;
            }
            double s[5] = {0, 0, 0, 0, 0};
            for (int i = 0; i < TAPS; ++i) {
                int j = pos + i; if (j >= TAPS) j -= TAPS;
                for (int q = 0; q < 5; ++q) s[q] += fir[i] * hist[q][j];
            }
            double L, R, wet;
            if (m == 0)      { L = s[0] + 0.55 * s[2] + 0.8 * s[3]; R = s[1] + 0.55 * s[2] + 0.8 * s[3]; L += 0.6 * s[4]; R += 0.6 * s[4]; wet = 0.16; }
            else if (m == 1) { double x = 1.5 * s[2] + 2.6 * s[3] + 0.3 * s[4]; L = 0.45 * exLp[0].run(s[0]) + x; R = 0.45 * exLp[1].run(s[1]) + x; wet = 0.10; }
            else {
                double x = 1.2 * inLp.run(s[2]) + 1.2 * meLp.run(s[3]) + 0.10 * s[2] + 0.8 * s[4];
                L = wall[0].run(s[0]) * 0.85 + 0.05 * s[0] + x; R = wall[1].run(s[1]) * 0.85 + 0.05 * s[1] + x;
                L += 0.9 * boom[0].run(L); R += 0.9 * boom[1].run(R); wet = 0.05;
                const double bb = cabinBass.load();
                if (bb > 0.001) {
                    if (std::fabs(bb - bassSet) > 1e-6) { bass[0].lowShelf(110, 6.0 * bb, RATE); bass[1].lowShelf(110, 6.0 * bb, RATE); bassSet = bb; }
                    L = bass[0].run(L); R = bass[1].run(R);
                }
            }
            // reflection off the ground, then a small diffuse space
            ground[0].write(L); ground[1].write(R);
            if (m == 0) { L += 0.30 * ground[0].read(173); R += 0.30 * ground[1].read(191); }
            double f[4], sum = 0;
            for (int i = 0; i < 4; ++i) { f[i] = fdLp[i].lp(fdn[i].read(fl[i])) * 0.80; sum += f[i]; }
            for (int i = 0; i < 4; ++i) fdn[i].write((i & 1 ? R : L) * 0.5 + f[i] - 0.5 * sum);
            L += wet * (f[0] + f[2] - f[3]) * 1.4; R += wet * (f[1] + f[3] - f[2]) * 1.4;
            L = dcOut[0].hp(L); R = dcOut[1].hp(R);

            // A recorder's level control: idle stays audible, full throttle does not clip.
            const double pk = 0.5 * (L * L + R * R);
            env += (pk > env ? 0.0009 : 0.00010) * (pk - env);
            const double lvl = std::sqrt(env) + 1e-4;
            const double g = std::pow(lvl / 0.9, -0.55) * 0.24;
            gain += 0.002 * (std::min(g, 1.6) - gain);
            const double fade = fade0 + (fade1 - fade0) * n / frames;
            L *= gain * vol * fade * 1.15; R *= gain * vol * fade * 1.15;
            out[2 * n]     = static_cast<float>(limit(L));
            out[2 * n + 1] = static_cast<float>(limit(R));
        }
    }

private:
    static constexpr int TAPS = 47;
    double fir[TAPS]{}, hist[5][TAPS]{};
    int pos = 0;
    Delay fdn[4], ground[2];
    double fl[4]{};
    OnePole fdLp[4], dcOut[2];
    Biquad boom[2], wall[2], exLp[2], inLp, meLp;
    Biquad bass[2];                          // parts build: cabin low shelf
    double bassSet = -1;
    double env = 0.0, gain = 0.3;
    static double limit(double x) {                                           // clean to 0.6, then rounds off
        const double a = std::fabs(x);
        if (a <= 0.6) return x;
        const double y = 0.6 + 0.38 * std::tanh((a - 0.6) / 0.38);
        return x < 0 ? -y : y;
    }
};

// =============================================================================
//  7. AUTO-DRIVER: works the pedals for the demo mode and for WAV rendering
// =============================================================================

class AutoDriver {
public:
    void reset() { tp = 0; phase = 0; top = 0; }
    void drive(Engine& e, double dt) {
        const Telemetry tm = e.telemetry();
        const EngineSpec& s = e.spec;
        tp += dt;
        double gas = 0, brk = 0;
        auto next = [&] { ++phase; tp = 0; };
        e.setClutch(0); e.setAutomatic(false);
        if (s.propeller) {                                                       // aircraft run-up
            switch (phase) {
                case 0: gas = 0;                              if (tp > 5)  next(); break;
                case 1: gas = 0.40 * smooth01(tp / 3);        if (tp > 5)  next(); break;
                case 2: gas = 0.40 * (1 - tp);                if (tp > 3)  next(); break;
                case 3: gas = smooth01(tp / 4);               if (tp > 10) next(); break;
                case 4: gas = 0.55;                           if (tp > 4)  next(); break;
                default: gas = 0;                             if (tp > 5) { phase = 0; tp = 0; } break;
            }
            e.setThrottle(gas); e.setBrake(0);
            return;
        }
        if (s.flap) {                                                            // gas, seconds
            static const double act[][2] = {{0, 1.6}, {0.7, 0.25}, {0, 1.1}, {1, 1.3}, {0, 1.4}, {0.45, 0.6}, {0, 0.35}, {0.5, 0.12}, {0, 0.16},
                                            {0.5, 0.12}, {0, 0.16}, {0.6, 0.2}, {0, 1.6}, {1, 3.6}, {0, 1.0}, {0.4, 0.9}, {0, 1.5}};
            const int steps = static_cast<int>(sizeof act / sizeof act[0]);
            if (tp > act[phase % steps][1]) next();
            e.setThrottle(act[phase % steps][0]); e.setBrake(0);
            return;
        }
        const bool canShift = !tm.shifting && tp > 0.35;
        const int  last = std::min(s.diesel ? 6 : 4, s.gears);
        switch (phase) {
            case 0: if (tp > 3.2) next(); break;                                 // start and settle
            case 1: gas = tp < 0.22 ? 0.40 : 0; if (tp > 1.3) next(); break;     // a small blip, then a bigger one
            case 2: gas = tp < 0.34 ? 0.80 : 0; if (tp > 1.6) next(); break;
            case 3:                                                              // up to the limiter and hold it there
                if (top == 0 && (tm.limiter || tp > 3)) top = tp;
                gas = top == 0 || tp < top + 0.65 ? 1.0 : 0;
                if (top > 0 && tp > top + 2.3) { top = 0; next(); e.shift(+1); }
                break;
            case 4:                                                              // brake and gas together: launch control
                gas = tp > 0.35 ? 1.0 : 0; brk = 1.0;
                if (tp > (tm.launch ? 1.5 : 0.55)) next();
                break;
            case 5:                                                              // flat out through the gears
                gas = 1.0;
                if (canShift && tm.gear > 0 && tm.rpm > s.redline * 0.975 && std::fabs(tm.slip) < 0.3) {
                    if (tm.gear < last) { e.shift(+1); tp = 0.36 + 0.001 * tm.gear; } else next();
                }
                if (tp > 9) next();
                break;
            case 6: gas = 0; if (tp > 1.0) { next(); if (tm.gear < s.gears) e.shift(+1); } break;     // lift
            case 7: gas = 0.25; if (tp > 1.8) { next(); e.shift(-1); } break;    // cruise
            case 8:                                                              // drop a gear and go again
                gas = 1.0;
                if (tp > 1.9 || (tp > 0.5 && tm.rpm > s.redline * 0.985)) next();
                break;
            case 9:                                                              // brake hard, down through the gears
                brk = 0.75;
                if (canShift && tm.gear > 1 && e.gearRpm(tm.gear - 1) < s.redline * 0.80) { e.shift(-1); tp = 0.01; }
                if (tm.kmh < 2) { e.neutral(); next(); }
                if (tp > 10) { e.neutral(); next(); }
                break;
            default: brk = 0.5; if (tp > 2.2) { phase = 1; tp = 0; } break;
        }
        e.setThrottle(gas); e.setBrake(brk);
    }
private:
    double tp = 0, top = 0; int phase = 0;
};

// =============================================================================
//  8. WAV FILES
// =============================================================================

class WavWriter {
public:
    bool open(const std::string& path) {
        f = std::fopen(path.c_str(), "wb");
        if (!f) return false;
        n = 0; header(); return true;
    }
    void write(const float* x, size_t samples) {
        if (!f) return;
        std::vector<unsigned char> b(samples * 2);
        for (size_t i = 0; i < samples; ++i) {
            int v = static_cast<int>(std::lround(clampd(x[i], -1, 1) * 32767));
            b[2 * i] = static_cast<unsigned char>(v & 255); b[2 * i + 1] = static_cast<unsigned char>((v >> 8) & 255);
        }
        std::fwrite(b.data(), 1, b.size(), f); n += static_cast<uint32_t>(b.size());
    }
    void close() { if (f) { std::fseek(f, 0, SEEK_SET); header(); std::fclose(f); f = nullptr; } }
    bool active() const { return f != nullptr; }
    ~WavWriter() { close(); }
private:
    FILE* f = nullptr; uint32_t n = 0;
    void u32(uint32_t v) { unsigned char b[4] = {(unsigned char)v, (unsigned char)(v >> 8), (unsigned char)(v >> 16), (unsigned char)(v >> 24)}; std::fwrite(b, 1, 4, f); }
    void u16(uint16_t v) { unsigned char b[2] = {(unsigned char)v, (unsigned char)(v >> 8)}; std::fwrite(b, 1, 2, f); }
    void header() {
        std::fwrite("RIFF", 1, 4, f); u32(36 + n); std::fwrite("WAVEfmt ", 1, 8, f);
        u32(16); u16(1); u16(2); u32(RATE); u32(RATE * 4); u16(4); u16(16);
        std::fwrite("data", 1, 4, f); u32(n);
    }
};

static bool renderFile(const EngineSpec& spec, const std::string& path, double seconds, int mic = 0, bool log = false) {
    Engine e(spec); Studio st; AutoDriver d; WavWriter w;
    st.mic = mic; st.volume = 0.9;
    if (!w.open(path)) { std::fprintf(stderr, "Cannot write %s\n", path.c_str()); return false; }
    e.start();
    const int block = 256; std::vector<float> buf(block * 2);
    const long total = static_cast<long>(seconds * RATE); double peakRpm = 0, peakKw = 0;
    for (long i = 0, k = 0; i < total; i += block, ++k) {
        d.drive(e, block / static_cast<double>(RATE));
        const double left = static_cast<double>(total - i) / RATE;
        st.render(e, buf.data(), block, clampd(left / 0.6, 0, 1), clampd((left - block / (double)RATE) / 0.6, 0, 1));
        w.write(buf.data(), buf.size());
        const Telemetry t = e.telemetry();
        peakRpm = std::max(peakRpm, t.rpm); peakKw = std::max(peakKw, t.kw);
        if (log && k % 19 == 0)
            std::printf("%6.2f rpm %6.0f gear %d v %5.1f thr %.2f map %.2f boost %.2f kW %5.0f\n",
                        static_cast<double>(i) / RATE, t.rpm, t.gear, t.kmh, t.throttle, t.map, t.boost, t.kw);
    }
    w.close();
    std::printf("%-22s -> %s   (peak %.0f rpm, %.0f kW)\n", spec.name.c_str(), path.c_str(), peakRpm, peakKw);
    return true;
}

// =============================================================================
//  9. LIVE AUDIO OUTPUT: talks straight to the operating system
// =============================================================================

using FillFn = std::function<void(float* stereo, int frames)>;
constexpr int BLOCK = 512;

static void toPcm(const float* in, int16_t* out, int n) {
    for (int i = 0; i < n; ++i) out[i] = static_cast<int16_t>(std::lround(clampd(in[i], -1, 1) * 32767));
}

#if defined(_WIN32)
class AudioOut {
public:
    bool start(FillFn fn, std::string& err) {
        fill = std::move(fn);
        WAVEFORMATEX wf{}; wf.wFormatTag = WAVE_FORMAT_PCM; wf.nChannels = 2; wf.nSamplesPerSec = RATE;
        wf.wBitsPerSample = 16; wf.nBlockAlign = 4; wf.nAvgBytesPerSec = RATE * 4;
        ev = CreateEvent(nullptr, FALSE, FALSE, nullptr);
        if (waveOutOpen(&dev, WAVE_MAPPER, &wf, reinterpret_cast<DWORD_PTR>(ev), 0, CALLBACK_EVENT) != MMSYSERR_NOERROR) {
            err = "no Windows audio output device could be opened"; return false;
        }
        run = true;
        th = std::thread([this] {
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_TIME_CRITICAL); flushDenormals();
            std::vector<float> f(BLOCK * 2);
            for (int i = 0; i < NB; ++i) {
                hdr[i] = WAVEHDR{}; hdr[i].lpData = reinterpret_cast<LPSTR>(pcm[i]); hdr[i].dwBufferLength = BLOCK * 4;
                waveOutPrepareHeader(dev, &hdr[i], sizeof(WAVEHDR)); hdr[i].dwFlags |= WHDR_DONE;
            }
            while (run) {
                bool any = false;
                for (auto& h : hdr) if (h.dwFlags & WHDR_DONE) {
                    fill(f.data(), BLOCK); toPcm(f.data(), reinterpret_cast<int16_t*>(h.lpData), BLOCK * 2);
                    h.dwFlags &= ~static_cast<DWORD>(WHDR_DONE); waveOutWrite(dev, &h, sizeof(WAVEHDR)); any = true;
                }
                if (!any) WaitForSingleObject(ev, 50);
            }
        });
        return true;
    }
    void stop() {
        if (!run) return;
        run = false; SetEvent(ev); th.join();
        waveOutReset(dev); for (auto& h : hdr) waveOutUnprepareHeader(dev, &h, sizeof(WAVEHDR));
        waveOutClose(dev); CloseHandle(ev);
    }
    ~AudioOut() { stop(); }
private:
    static constexpr int NB = 5;
    HWAVEOUT dev = nullptr; HANDLE ev = nullptr; WAVEHDR hdr[NB]{}; int16_t pcm[NB][BLOCK * 2]{};
    std::thread th; std::atomic<bool> run{false}; FillFn fill;
};

#elif defined(__APPLE__)
class AudioOut {
public:
    bool start(FillFn fn, std::string& err) {
        fill = std::move(fn);
        AudioStreamBasicDescription d{}; d.mSampleRate = RATE; d.mFormatID = kAudioFormatLinearPCM;
        d.mFormatFlags = kLinearPCMFormatFlagIsSignedInteger | kLinearPCMFormatFlagIsPacked;
        d.mBytesPerPacket = d.mBytesPerFrame = 4; d.mFramesPerPacket = 1; d.mChannelsPerFrame = 2; d.mBitsPerChannel = 16;
        if (AudioQueueNewOutput(&d, cb, this, nullptr, nullptr, 0, &q) != noErr) { err = "no macOS audio output could be opened"; return false; }
        run = true;
        for (int i = 0; i < 4; ++i) { AudioQueueBufferRef b; AudioQueueAllocateBuffer(q, BLOCK * 4, &b); cb(this, q, b); }
        AudioQueueStart(q, nullptr); return true;
    }
    void stop() { if (run) { run = false; AudioQueueStop(q, true); AudioQueueDispose(q, true); } }
    ~AudioOut() { stop(); }
private:
    static void cb(void* u, AudioQueueRef q, AudioQueueBufferRef b) {
        auto* self = static_cast<AudioOut*>(u); if (!self->run) return;
        flushDenormals(); float f[BLOCK * 2]; self->fill(f, BLOCK);
        toPcm(f, static_cast<int16_t*>(b->mAudioData), BLOCK * 2);
        b->mAudioDataByteSize = BLOCK * 4; AudioQueueEnqueueBuffer(q, b, 0, nullptr);
    }
    AudioQueueRef q = nullptr; std::atomic<bool> run{false}; FillFn fill;
};

#else   // Linux: ALSA, loaded at run time so no -dev package is needed (works with PipeWire / PulseAudio too)
static void alsaSilent(const char*, int, const char*, int, const char*, ...) {}

class AudioOut {
public:
    bool start(FillFn fn, std::string& err) {
        fill = std::move(fn);
        lib = dlopen("libasound.so.2", RTLD_NOW);
        if (!lib) { err = "libasound.so.2 (ALSA) is not installed"; return false; }
        auto open = reinterpret_cast<int (*)(void**, const char*, int, int)>(dlsym(lib, "snd_pcm_open"));
        auto params = reinterpret_cast<int (*)(void*, int, int, unsigned, unsigned, int, unsigned)>(dlsym(lib, "snd_pcm_set_params"));
        writei = reinterpret_cast<long (*)(void*, const void*, unsigned long)>(dlsym(lib, "snd_pcm_writei"));
        recover = reinterpret_cast<int (*)(void*, int, int)>(dlsym(lib, "snd_pcm_recover"));
        closeFn = reinterpret_cast<int (*)(void*)>(dlsym(lib, "snd_pcm_close"));
        // ALSA prints its own complaints to stderr; keep them off the dashboard.
        auto quiet = reinterpret_cast<int (*)(void*)>(dlsym(lib, "snd_lib_error_set_handler"));
        if (quiet) quiet(reinterpret_cast<void*>(&alsaSilent));
        if (!open || !params || !writei || !recover || !closeFn || open(&pcm, "default", 0, 0) < 0) { err = "no ALSA output device could be opened"; return false; }
        if (params(pcm, 2 /*S16_LE*/, 3 /*interleaved*/, 2, RATE, 1, 45000) < 0) { closeFn(pcm); err = "the audio device refused 48 kHz stereo"; return false; }
        run = true;
        th = std::thread([this] {
            flushDenormals();
            std::vector<float> f(BLOCK * 2); std::vector<int16_t> s(BLOCK * 2);
            while (run) {
                fill(f.data(), BLOCK); toPcm(f.data(), s.data(), BLOCK * 2);
                int done = 0;
                while (done < BLOCK && run) {
                    long r = writei(pcm, s.data() + done * 2, static_cast<unsigned long>(BLOCK - done));
                    if (r < 0) { if (recover(pcm, static_cast<int>(r), 1) < 0) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); break; } }
                    else done += static_cast<int>(r);
                }
            }
        });
        return true;
    }
    void stop() { if (run) { run = false; th.join(); closeFn(pcm); } }
    ~AudioOut() { stop(); }
private:
    void *lib = nullptr, *pcm = nullptr;
    long (*writei)(void*, const void*, unsigned long) = nullptr;
    int (*recover)(void*, int, int) = nullptr; int (*closeFn)(void*) = nullptr;
    std::thread th; std::atomic<bool> run{false}; FillFn fill;
};
#endif

// =============================================================================
//  10. KEYBOARD AND SCREEN
// =============================================================================

// Send a UTF-8 string to the terminal in one go.
static void screenWrite(const std::string& s) {
#if defined(_WIN32)
    const int n = MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), nullptr, 0);
    std::wstring w(static_cast<size_t>(n), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), &w[0], n);
    DWORD done = 0;
    WriteConsoleW(GetStdHandle(STD_OUTPUT_HANDLE), w.data(), static_cast<DWORD>(n), &done, nullptr);
#else
    std::fwrite(s.data(), 1, s.size(), stdout); std::fflush(stdout);
#endif
}

enum Key { KNone = 0, KUp = 1000, KDown, KLeft, KRight };

#if defined(_WIN32)
  #define KEYS_ON  ""
  #define KEYS_OFF ""
#else
  #define KEYS_ON  "\x1b[>11u\x1b[?1004h"        // ask for key-up and focus reports; others ignore this
  #define KEYS_OFF "\x1b[?1004l\x1b[<u"
#endif

class Console {
public:
    bool gas = false, braking = false, clutch = false, handbrake = false;
    bool menuNav = false;                            // v3: parts menu open, arrows/W/S navigate instead of driving
    bool realKeys = false;                                           // true once we know the terminal reports key-up
    double gasLevel() const { return gas ? (realKeys || repeating ? 1.0 : 0.35) : 0.0; }

#if defined(_WIN32)
    Console() {
        hin = GetStdHandle(STD_INPUT_HANDLE); hout = GetStdHandle(STD_OUTPUT_HANDLE);
        GetConsoleMode(hin, &oldIn); GetConsoleMode(hout, &oldOut); oldCp = GetConsoleOutputCP();
        SetConsoleMode(hin, ENABLE_EXTENDED_FLAGS | ENABLE_WINDOW_INPUT);
        SetConsoleMode(hout, oldOut | 0x0001 | 0x0004 /*ANSI colours*/); SetConsoleOutputCP(65001);
        enter(); realKeys = true;
    }
    ~Console() { leave(); SetConsoleMode(hin, oldIn); SetConsoleMode(hout, oldOut); SetConsoleOutputCP(oldCp); }
    std::vector<int> poll() {                                        // Windows reports real key-up events
        std::vector<int> keys; DWORD n = 0;
        while (GetNumberOfConsoleInputEvents(hin, &n) && n > 0) {
            INPUT_RECORD r; DWORD got = 0; if (!ReadConsoleInputW(hin, &r, 1, &got) || !got) break;
            if (r.EventType == FOCUS_EVENT && !r.Event.FocusEvent.bSetFocus) gas = braking = clutch = handbrake = false;
            if (r.EventType != KEY_EVENT) continue;
            const auto& k = r.Event.KeyEvent; const bool down = k.bKeyDown != 0; const WORD vk = k.wVirtualKeyCode;
            int code = 0;
            if (vk == VK_UP) code = KUp; else if (vk == VK_DOWN) code = KDown; else if (vk == VK_LEFT) code = KLeft; else if (vk == VK_RIGHT) code = KRight;
            else if (k.uChar.UnicodeChar) code = k.uChar.UnicodeChar;
            if (vk == VK_UP || vk == VK_DOWN) {                               // v3: real arrows keep their identity
                const bool up = vk == VK_UP;
                if (menuNav) {                                               // menu open: arrows navigate, never drive
                    if (!down) { if (up) gas = false; else braking = false; }
                    if (down && code) keys.push_back(code);
                    continue;
                }
                if (up) gas = down; else braking = down;
                if (down) keys.push_back(up ? KUp : KDown);
                continue;
            }
            if (vk == 'W') { if (menuNav) { if (!down) gas = false; else keys.push_back('w'); continue; } gas = down; if (down) keys.push_back('w'); continue; }
            if (vk == 'S') { if (menuNav) { if (!down) braking = false; else keys.push_back('s'); continue; } braking = down; if (down) keys.push_back('s'); continue; }
            if (vk == 'V') { clutch = down; continue; }
            if (vk == 'H') { handbrake = down; continue; }
            if (down && held(vk)) continue;                          // ignore auto-repeat, one press is one action
            if (vk < 256) isDown[vk] = down;
            if (down && code) keys.push_back(code);
        }
        return keys;
    }
private:
    bool repeating = false, isDown[256]{};
    bool held(WORD vk) const { return vk < 256 && isDown[vk] && vk != VK_OEM_PLUS && vk != VK_OEM_MINUS && vk != VK_ADD && vk != VK_SUBTRACT; }
    HANDLE hin, hout; DWORD oldIn = 0, oldOut = 0; UINT oldCp = 0;
#else
    Console() {
        tcgetattr(0, &old); termios t = old; t.c_lflag &= ~static_cast<tcflag_t>(ICANON | ECHO); t.c_cc[VMIN] = 0; t.c_cc[VTIME] = 0;
        tcsetattr(0, TCSANOW, &t); enter();
    }
    ~Console() { leave(); tcsetattr(0, TCSANOW, &old); }
    // Modern terminals (kitty, Ghostty, WezTerm, foot, iTerm2, recent others) can report when
    // a key is let go; we ask for that. Older ones only repeat a held key, so there the first
    // press is held until repeat begins, and the pedal lifts soon after the repeats stop.
    std::vector<int> poll() {
        std::vector<int> keys; char b[256]; ssize_t n;
        while ((n = read(0, b, sizeof b)) > 0) in.append(b, static_cast<size_t>(n));
        const auto now = Clock::now();
        size_t i = 0;
        while (i < in.size()) {
            const unsigned char c = static_cast<unsigned char>(in[i]);
            if (c != 27) { press(c, 1, now, keys); ++i; continue; }
            if (i + 1 >= in.size()) { ++i; continue; }                           // a lone Escape key
            if (in[i + 1] != '[' && in[i + 1] != 'O') { i += 2; continue; }
            size_t e = i + 2;
            while (e < in.size() && !(in[e] >= '@' && in[e] <= '~')) ++e;
            if (e >= in.size()) break;                                           // sequence not complete yet
            sequence(in.substr(i + 2, e - i - 2), in[e], now, keys);
            i = e + 1;
        }
        in.erase(0, i);
        if (!realKeys) {
            if (now > gasUntil) gas = repeating = false;
            if (now > brakeUntil) braking = false;
            if (now > clutchUntil) clutch = false;
            if (now > handUntil) handbrake = false;
        }
        return keys;
    }
private:
    using Clock = std::chrono::steady_clock;
    Clock::time_point gasUntil{}, brakeUntil{}, clutchUntil{}, handUntil{};
    std::string in; bool repeating = false;

    void sequence(const std::string& p, char end, Clock::time_point now, std::vector<int>& keys) {
        if (end == 'O' && p.empty()) { gas = braking = clutch = handbrake = false; return; }   // window lost focus
        int code = 0, mods = 1, event = 1;
        std::sscanf(p.c_str(), "%d", &code);
        const size_t semi = p.find(';');
        if (semi != std::string::npos) std::sscanf(p.c_str() + semi + 1, "%d:%d", &mods, &event);
        if (end == 'u') { realKeys = true; if (((mods - 1) & 4) && code == 'c') code = 3; }
        else if (end >= 'A' && end <= 'D') { const int k[4] = {KUp, KDown, KRight, KLeft}; code = k[end - 'A']; }
        else return;
        press(code, event, now, keys);
    }
    void press(int k, int event, Clock::time_point now, std::vector<int>& keys) {   // event: 1 down, 2 repeat, 3 up
        if (k >= 'A' && k <= 'Z') k += 32;
        if (menuNav && (k == KUp || k == KDown)) { if (event != 3) keys.push_back(k); return; }
        if (k == KUp) k = 'w';
        if (k == KDown) k = 's';
        auto pedalKey = [&](bool& on, Clock::time_point& until) {
            if (realKeys) { on = event != 3; return; }
            if (on && k == 'w') repeating = true;
            until = now + std::chrono::milliseconds(on ? 140 : 560); on = true;
        };
        if (k == 'w') pedalKey(gas, gasUntil);
        else if (k == 's') pedalKey(braking, brakeUntil);
        else if (k == 'v') { pedalKey(clutch, clutchUntil); return; }
        else if (k == 'h') { pedalKey(handbrake, handUntil); return; }
        else if (event == 2 && k != '+' && k != '=' && k != '-') return;             // one press is one action
        if (event != 3) keys.push_back(k);
    }
    termios old{};
#endif
    static void enter() { screenWrite("\x1b[?1049h\x1b[?25l\x1b[2J" KEYS_ON); }
    static void leave() { screenWrite(KEYS_OFF "\x1b[0m\x1b[?25h\x1b[?1049l"); }
};

static std::string bar(double x, int width, double redFrom = 2) {
    static const char* part[8] = {" ", "\u258F", "\u258E", "\u258D", "\u258C", "\u258B", "\u258A", "\u2589"};
    x = clampd(x, 0, 1);
    std::string s; const double cells = x * width; const int full = static_cast<int>(cells);
    for (int i = 0; i < width; ++i) {
        const double u = (i + 0.5) / width;
        s += u > redFrom ? "\x1b[38;5;196m" : (u > redFrom - 0.18 ? "\x1b[38;5;214m" : "\x1b[38;5;78m");
        if (i < full) s += "\u2588";
        else if (i == full) { s += "\x1b[48;5;236m"; s += part[static_cast<int>((cells - full) * 8)]; s += "\x1b[49m"; }
        else s += "\x1b[48;5;236m \x1b[49m";
    }
    return s + "\x1b[0m";
}

// Fills from the middle: right when speeding up, left when braking. Full scale is 1.6 g.
static std::string gMeter(double g, int width) {
    const int mid = width / 2, n = static_cast<int>(std::lround(clampd(g / 1.6, -1, 1) * mid));
    std::string s;
    for (int i = 0; i < width; ++i) {
        s += i >= mid && i < mid + n ? "\x1b[48;5;78m" : (i < mid && i >= mid + n ? "\x1b[48;5;214m" : "\x1b[48;5;236m");
        s += i == mid ? "\u258F" : " ";
    }
    return s + "\x1b[0m";
}

// =============================================================================
//  10a. CONTROLLER RUMBLE MODEL  -  local addition
// =============================================================================
//  Controller motors cannot render single combustions: a V8 at idle already fires
//  about 45 times a second, and the motors (and Bluetooth) smear anything that fast
//  into one steady buzz. So this model drives them with what a hand can feel:
//
//   * Level: both motors rise a lot from idle to redline, rise with load, and drop
//     when the throttle is lifted. The heavy low-frequency motor (left) carries the
//     big, slow engines; the small high-frequency motor (right) carries small,
//     high-revving ones, and takes over more as the revs climb.
//   * Beat: the engine's firing pattern (every cylinder, the difference between the
//     banks, and the header lengths) is turned into a repeating waveform over the
//     engine cycle and played back at the crank's speed, so it keeps step with RPM.
//     Only the slow part, below about 20 Hz, is kept. What is left is the lope of a
//     cross-plane V8, the potato-potato of a V-twin, the off-beat of an unequal
//     boxer: all once or twice per engine cycle, a few Hz at idle. When the revs
//     push the beat too fast to feel, it fades into a steady level instead.
//   * Texture: turbos add a flutter that quickens with boost, diesels a hard
//     clatter, rotaries and two-strokes a fast "brap".
//  The character comes from the engine spec, so an engine added later gets its own.

static constexpr int kRumbleHarm = 10;          // cycle orders 1..10 kept for the beat

struct RumbleOut { double low = 0, high = 0; };

// Smooth fade: 1 at or below a, 0 at or above b.
static double rumbleFade(double x, double a, double b) {
    const double u = clampd((x - a) / (b - a), 0, 1);
    return 1 - u * u * (3 - 2 * u);
}

class RumbleModel {
public:
    void reset() { *this = RumbleModel(); }

    RumbleOut step(const Telemetry& t, int eng, bool on, bool fresh, double dt) {
        RumbleOut o;
        if (!on || !fresh) { wasRunning = false; return o; }
        dt = clampd(dt, 0.0005, 0.05);
        if (eng != lastEng) { if (lastEng >= 0) swapKick = 1; lastEng = eng; phase = 0; rough = 0; }
        const double idle = std::max(300.0, t.idleRpm), red = std::max(idle + 500.0, t.redlineRpm);
        const double n = clampd((t.rpm - idle) / (red - idle), 0, 1);          // 0 at idle, 1 at redline
        const double gas = clampd(t.throttle, 0, 1);
        load += (gas - load) * (1 - std::exp(-dt / 0.08));

        if (t.shifting && !wasShifting) { shiftKick = 1; joltT = 0; }   // a shift began: start the gear-change jolt
        wasShifting = t.shifting;
        shiftKick *= std::exp(-dt / 0.07); swapKick *= std::exp(-dt / 0.25);

        double low = 0, high = 0;
        if (t.running) {
            // ---- character from the spec ----------------------------------
            const double per = t.litres / std::max(1, t.cylinders);             // litres per cylinder
            const double heavy = clampd(0.50 + 0.45 * std::log(std::max(0.05, per) / 0.5) / std::log(6.0)
                                        + 0.10 * std::log(std::max(0.1, t.litres) / 3.0), 0.30, 1.0);
            double loShare = 0.58 + 0.42 * heavy, hiShare = 1.25 - 0.70 * heavy;
            if (t.diesel)    { loShare *= 1.05; hiShare *= 1.15; }
            if (t.twoStroke) { loShare *= 0.70; hiShare *= 1.20; }
            if (t.rotary)    { loShare *= 0.85; hiShare *= 1.15; }
            if (t.flap)      { loShare *= 0.80; hiShare *= 1.10; }

            // ---- level: idle is light, redline is strong, load adds -----------
            const double lift = (1 - gas) * clampd((t.rpm - idle * 1.25) / (idle * 1.5), 0, 1);   // overrun
            // Level follows engine RPM: gentle at idle, rising steadily toward redline.
            // Throttle/load only trims it, so a blip at idle stays light.
            const double level = (0.12 + 0.730 * std::pow(n, 1.25)) * (0.86 + 0.14 * load) * (1 - 0.30 * lift)
                                 + 0.04 * load * n;

            // ---- beat: the slow part of the firing pattern, at crank speed ----
            const double cycleDeg = std::max(180.0, t.cycleDeg);
            const double fc = std::max(0.0, t.rpm) / 60.0 * 360.0 / cycleDeg;    // engine cycles per second
            // Faster than about 8 cycles a second, play the same pattern slowed down by whole
            // halvings (an octave or two lower), so the beat stays in step with RPM but slow
            // enough for the motors and the hand: it keeps quickening as the revs rise.
            double fp = fc;
            for (int h = 0; h < 6 && fp > 8.5; ++h) fp *= 0.5;
            phase += fp * dt; phase -= std::floor(phase);
            double wT = 0, wB = 0, wH = 0;
            for (int k = 1; k <= kRumbleHarm; ++k) {
                // Once or twice per cycle (lope, potato-potato, off-beat) is judged at the played,
                // slowed rate; faster pattern parts (the firing pulses themselves) only count if
                // they are slow enough in real time, so a smooth four stays smooth.
                const double f = k <= 2 ? k * fp : k * fc;
                const double keep = rumbleFade(f, 12.0, 22.0);
                if (keep <= 0) break;
                const double a = 2 * PI * k * phase, c = std::cos(a), s = std::sin(a);
                wT += keep * (t.hTotRe[k - 1] * c - t.hTotIm[k - 1] * s);
                wB += keep * (t.hBnkRe[k - 1] * c - t.hBnkIm[k - 1] * s);
                wH += keep * (t.hHdrRe[k - 1] * c - t.hHdrIm[k - 1] * s);
            }
            double wave = 2.0 * wT + 1.3 * wB + 1.6 * wH;
            if (t.diesel) wave *= 1.2;
            // Lumps push harder than the gaps between them drop, so the beat never cancels the level.
            double beat = 1 + 1.15 * wave;
            beat = beat > 0 ? std::pow(beat, 1.25) : 0.0;
            beat = std::min(beat, 2.4);

            // ---- texture ------------------------------------------------------
            double tex = 1;
            const double boostN = t.boostMax > 0.05 ? clampd(t.boost / t.boostMax, 0, 1) : 0;
            if (t.turbo) {
                texPh += dt * (7.0 + 11.0 * boostN + 4.0 * n); texPh -= std::floor(texPh);
                tex *= 1 + (0.05 + 0.24 * boostN) * std::sin(2 * PI * texPh);
            }
            if (t.rotary || t.twoStroke || t.flap) {
                brapPh += dt * (15.0 + 9.0 * n); brapPh -= std::floor(brapPh);
                const double d = 0.5 + 0.5 * std::sin(2 * PI * brapPh);
                tex *= 1 + (t.flap ? 0.45 : 0.28) * (1 - 0.5 * n) * (d * d - 0.35);
            }
            double clatter = 1;
            if (t.diesel) {
                clatPh += dt * (10.0 + 9.0 * n); clatPh -= std::floor(clatPh);
                const double d = 0.5 + 0.5 * std::sin(2 * PI * clatPh);
                clatter = 1 + 0.50 * (d * d * d * d - 0.2);
            }

            // Rough running (burn variation, and the idle lope of a big cam) as a slow random wander.
            roughT -= dt;
            if (roughT <= 0) { roughT = 1.0 / (5.0 + 6.0 * n); roughTarget = rng.bi(); }
            rough += (roughTarget - rough) * (1 - std::exp(-dt / 0.035));
            const double wander = 1 + (0.6 * t.burnVar + 0.10 * (1 - n)) * rough * 2.0;

            low  = level * loShare * beat * tex * wander;
            high = level * hiShare * (0.55 + 0.45 * beat) * tex * clatter * (1 + 0.30 * boostN) * (0.62 + 0.38 * n + 0.20 * load);
            if (t.turbo) high *= 1 + 0.25 * boostN;

            if (t.limiter) { limiterPh += dt * 11; if (std::fmod(limiterPh, 1.0) > 0.55) { low *= 0.30; high *= 0.30; } }
            wasRunning = true;
        } else if (t.cranking) {
            // Starter motor: a coarse, slow churn until the engine catches.
            crankPh += dt * 11; const double c = 0.5 + 0.5 * std::sin(2 * PI * crankPh);
            low = 0.35 + 0.35 * c; high = 0.15 + 0.2 * c;
            wasRunning = false;
        } else {
            if (wasRunning) swapKick = std::max(swapKick, 0.8);   // a last shudder as it dies
            wasRunning = false;
            phase = 0;
        }
        low  = std::max(low, 0.9 * shiftKick); high = std::max(high, 0.5 * shiftKick);
        low  = std::max(low, 0.7 * swapKick);
        // v4 ABS pulses: while the foot-brake ABS is actually intervening, each pressure release is a
        // distinct knock on both motors, in step with the ABS itself (the release flag comes from the
        // simulation, ~14 a second). Between releases the engine rumble drops back so each knock stands
        // out, but it is still there, so the engine's character is not lost.
        if (t.absActive && !t.handbrake) {
            if (t.absDump) {
                if (!absDumpWas) absPulse = 1;          // a release just began
                absDumpWas = true;
            } else absDumpWas = false;
            absPulse *= std::exp(-dt / 0.020);
            low  = low  * 0.45 + 0.85 * absPulse;
            high = high * 0.45 + 0.95 * absPulse;
            low = std::min(low, 1.0); high = std::min(high, 1.0);
        } else { absDumpWas = false; absPulse = 0; }
        // E-brake: locked tyres scrub, a rough low rumble that fades as the car stops.
        if (t.handbrake && t.kmh > 6) {
            scrPh += dt * 23.0; scrPh -= std::floor(scrPh);
            const double sp = clampd(t.kmh / 60.0, 0, 1);
            low  = std::max(low,  (0.30 + 0.25 * sp) * (0.75 + 0.25 * std::sin(2 * PI * scrPh)));
            high = std::max(high, (0.25 + 0.30 * sp) * (0.6 + 0.4 * std::sin(2 * PI * scrPh * 1.7)));
        }
        // Gear-change jolt: a brief dip that cuts through the rumble, then a strong pulse on both
        // motors, so a shift is felt as a distinct knock even when the high-RPM rumble is strong.
        if (joltT >= 0) {
            if (joltT < 0.035) { low *= 0.10; high *= 0.10; }
            else if (joltT < 0.105) {
                const double u = (joltT - 0.035) / 0.070, env = 1 - 0.35 * u;   // full at the start, easing off
                low = std::max(low, env); high = std::max(high, 0.95 * env);
            }
            joltT += dt;
            if (joltT >= 0.105) joltT = -1;
        }
        o.low = clampd(low, 0, 1); o.high = clampd(high, 0, 1);
        return o;
    }

private:
    double phase = 0, crankPh = 0, limiterPh = 0, shiftKick = 0, swapKick = 0;
    double joltT = -1;
    double absPh = 0, scrPh = 0; bool absDumpWas = false; double absPulse = 0;                          // time into the gear-change jolt, < 0 when idle
    double texPh = 0, brapPh = 0, clatPh = 0, load = 0;
    double rough = 0, roughTarget = 0, roughT = 0;
    bool wasShifting = false, wasRunning = false;
    int lastEng = -1;
    Rng rng;
};

// =============================================================================
//  10b. XBOX-STYLE CONTROLLER (Windows, XInput)  -  local addition
// =============================================================================
//  XInput is loaded at run time (xinput1_4, then 1_3, then 9_1_0), so the program
//  still starts on a Windows without it, and the keyboard keeps working either way.

#if defined(_WIN32)
struct PadSample {
    bool connected = false;
    int index = -1;
    unsigned buttons = 0;          // XINPUT_GAMEPAD_* bits, plus LT/RT as 0x10000/0x20000
    double rt = 0, lt = 0;         // triggers, 0..1 after the dead zone
    double lx = 0, ly = 0;         // left stick, -1..1 after the dead zone
    double ry = 0;                 // right stick up/down, -1..1 after the dead zone
};

class Gamepad {
public:
    Gamepad() {
        for (const char* dll : {"xinput1_4.dll", "xinput1_3.dll", "xinput9_1_0.dll"}) {
            lib = LoadLibraryA(dll);
            if (lib) { getState = reinterpret_cast<GetStateFn>(reinterpret_cast<void*>(GetProcAddress(lib, "XInputGetState")));
                       setState = reinterpret_cast<SetStateFn>(reinterpret_cast<void*>(GetProcAddress(lib, "XInputSetState")));
                       if (getState && setState) break;
                       FreeLibrary(lib); lib = nullptr; getState = nullptr; setState = nullptr; }
        }
        worker = std::thread([this] { loop(); });
    }
    ~Gamepad() { stopAll(); if (worker.joinable()) worker.join(); if (lib) FreeLibrary(lib); }

    bool available() const { return lib != nullptr; }
    PadSample sample() const { std::lock_guard<std::mutex> l(mx); return cur; }
    // Called by the screen thread with the latest engine state.
    void feed(const Telemetry& t, int engine, bool rumble) {
        std::lock_guard<std::mutex> l(mx); tel = t; eng = engine; rumbleOn = rumble; fedAt = std::chrono::steady_clock::now();
    }
    void stopAll() { quit = true; }

private:
    struct XGamepad { WORD buttons; BYTE lt, rt; SHORT lx, ly, rx, ry; };
    struct XState { DWORD packet; XGamepad pad; };
    struct XVibration { WORD left, right; };
    using GetStateFn = DWORD (WINAPI*)(DWORD, XState*);
    using SetStateFn = DWORD (WINAPI*)(DWORD, XVibration*);

    HMODULE lib = nullptr; GetStateFn getState = nullptr; SetStateFn setState = nullptr;
    mutable std::mutex mx;
    PadSample cur; Telemetry tel; int eng = -1; bool rumbleOn = true;
    std::chrono::steady_clock::time_point fedAt = std::chrono::steady_clock::now();
    std::atomic<bool> quit{false};
    std::thread worker;

    static double trig(BYTE v) { const double d = 30; return v <= d ? 0 : (v - d) / (255 - d); }
    static double stick(SHORT v, SHORT other, double& o) {
        const double x = v, y = other, m = std::sqrt(x * x + y * y), dz = 7849;
        if (m <= dz) { o = 0; return 0; }
        const double s = std::min(1.0, (m - dz) / (32767 - dz)) / m; o = y * s; return x * s;
    }

    void loop() {
        RumbleModel rumble;
        int active = -1; WORD lastL = 1, lastR = 1;
        auto prev = std::chrono::steady_clock::now();
        double scanWait = 0;

        while (!quit) {
            const auto now = std::chrono::steady_clock::now();
            const double dt = std::min(0.05, std::chrono::duration<double>(now - prev).count()); prev = now;

            // ---- read the controller --------------------------------------
            PadSample s;
            if (getState) {
                if (active < 0) {
                    scanWait -= dt;
                    if (scanWait <= 0) { scanWait = 1.0; for (DWORD i = 0; i < 4 && active < 0; ++i) { XState st{}; if (getState(i, &st) == ERROR_SUCCESS) active = static_cast<int>(i); } }
                }
                if (active >= 0) {
                    XState st{};
                    if (getState(static_cast<DWORD>(active), &st) == ERROR_SUCCESS) {
                        s.connected = true; s.index = active;
                        const auto& p = st.pad;
                        s.buttons = p.buttons;
                        s.rt = trig(p.rt); s.lt = trig(p.lt);
                        if (s.rt > 0.08) s.buttons |= 0x10000;
                        if (s.lt > 0.08) s.buttons |= 0x20000;
                        s.lx = stick(p.lx, p.ly, s.ly);
                        stick(p.rx, p.ry, s.ry);
                    } else { active = -1; scanWait = 0.5; }
                }
            }
            { std::lock_guard<std::mutex> l(mx); cur = s; }

            // ---- rumble that follows the engine (see RumbleModel) ----------
            Telemetry t; int e; bool on; double sinceFed;
            { std::lock_guard<std::mutex> l(mx); t = tel; e = eng; on = rumbleOn; sinceFed = std::chrono::duration<double>(now - fedAt).count(); }
            const RumbleOut ro = rumble.step(t, e, on, sinceFed < 0.5, dt);
            const WORD wl = static_cast<WORD>(ro.low * 65535), wr = static_cast<WORD>(ro.high * 65535);
            if (setState && active >= 0 && s.connected && (wl != lastL || wr != lastR)) {
                XVibration v{wl, wr}; setState(static_cast<DWORD>(active), &v); lastL = wl; lastR = wr;
            }
            if (!s.connected) { lastL = lastR = 1; }

            std::this_thread::sleep_for(std::chrono::milliseconds(4));
        }
        if (setState) for (DWORD i = 0; i < 4; ++i) { XVibration v{0, 0}; setState(i, &v); }
    }
};

static Gamepad* g_padForExit = nullptr;
static BOOL WINAPI padCtrlHandler(DWORD type) {
    if (g_padForExit) { g_padForExit->stopAll(); Sleep(60); }
    return FALSE;                                   // let the default handler end the program
}
#endif

// =============================================================================
//  11. THE INTERACTIVE PROGRAM
// =============================================================================

// v3 dyno: a separate copy of the engine (with its fitted parts) is held at speed on a virtual brake,
// full throttle, swept from idle to redline. Crank torque and power are read once each step settles.
struct DynoPoint { double rpm, nm, hp; };
struct DynoResult {
    std::vector<DynoPoint> pts;
    double peakHp = 0, peakHpRpm = 0, peakNm = 0, peakNmRpm = 0;
    bool valid = false;
};
static DynoResult runDyno(const EngineSpec& s, const Parts& p) {
    DynoResult d;
    Engine e(s); e.applyParts(p); e.dynoBegin();
    double a = 0, b = 0, c = 0, dd = 0;
    const double lo = s.redline < 1500 ? s.idle * 1.15 : std::max(1000.0, s.idle * 1.15), hi = s.redline;   // slow diesels never see 1000
    const int N = 26;
    for (int i = 0; i < N; ++i) {
        const double r = lo + (hi - lo) * i / (N - 1);
        e.dynoRpm(r);
        const int settle = static_cast<int>(SR * 0.35), avg = static_cast<int>(SR * 0.20);
        for (int k = 0; k < settle; ++k) e.step(a, b, c, dd);
        double sum = 0;
        for (int k = 0; k < avg; ++k) { e.step(a, b, c, dd); sum += e.dynoTorque(); }
        DynoPoint q; q.rpm = r; q.nm = sum / avg; q.hp = q.nm * r * 2 * PI / 60 / 745.7;
        d.pts.push_back(q);
        if (q.hp > d.peakHp) { d.peakHp = q.hp; d.peakHpRpm = r; }
        if (q.nm > d.peakNm) { d.peakNm = q.nm; d.peakNmRpm = r; }
    }
    d.valid = true;
    return d;
}

// v5: throttle curve. Small and medium pulls give finer, gentler throttle; full pull is still full throttle.
// Applied to the keyboard gas (W), the controller RT and the number-key throttle latches. Auto-drive is not changed.
static double throttleCurve(double pull) {
    pull = clampd(pull, 0, 1);
    return std::pow(pull, 1.6);
}

static std::atomic<bool> g_quit{false};

// Race timers: 0-60 mph (0-100 km/h in km/h mode), 1/8 mile, 1/4 mile and 1 mile.
// Armed by a reset while stopped; the clock starts only once the car actually moves.
// v5: gearing presets for the Gear ratios screen. Each gear gets a multiplier that blends from the
// first-gear scale to the top-gear scale; the final-drive multiplier stays whatever the user set.
struct GearPreset { const char* name; double first, top; const char* what; };
static const GearPreset kGearPresets[] = {
    {"Stock gearing",        1.00, 1.00, "the gearbox as built"},
    {"Salt flats (tall)",    0.72, 0.55, "very tall: slower to speed, top speed depends on rpm in the gear used"},
    {"Highway",              0.95, 0.78, "tall top gears for low cruising rpm"},
    {"Spirited driving",     1.10, 0.95, "livelier pull, slightly taller top"},
    {"Racing",               1.20, 1.05, "shorter for acceleration on track"},
    {"Drag race",            1.45, 1.15, "short gearing; launches limited by clutch slip and wheelspin"},
    {"Hill climb / towing",  1.70, 1.40, "shortest: steep climbs and heavy loads"},
};
static const int kNGearPresets = 7;
static double gearPresetMul(int preset, int g, int ng) {
    if (preset <= 0 || preset >= kNGearPresets) return 1.0;
    const double u = ng > 1 ? static_cast<double>(std::min(g, ng) - 1) / (ng - 1) : 1.0;
    return kGearPresets[preset].first + (kGearPresets[preset].top - kGearPresets[preset].first) * u;
}
// Which preset the current gear multipliers match (-1 = custom). finalMul is separate.
static int gearPresetMatch(const Parts& p, int ng) {
    if (std::fabs(p.finalMul - 1.0) > 1e-9) return -1;   // a changed final drive counts as custom
    for (int pr = 0; pr < kNGearPresets; ++pr) {
        bool ok = true;
        for (int g = 1; g <= ng && g <= 18; ++g) if (std::fabs(p.gearMul[g] - gearPresetMul(pr, g, ng)) > 1e-6) { ok = false; break; }
        if (ok) return pr;
    }
    return -1;
}

struct RaceTimers {
    enum State { Idle, Armed, Running, Done } state = Idle;
    double clock = 0, dist0 = 0, lastDist = 0, elapsed = 0;
    double lastKmh = 0;
    double split[4] = {-1, -1, -1, -1};          // <0 = not reached yet
    double trap[4] = {-1, -1, -1, -1};           // v3: speed (km/h) when each split was reached
    bool mph = false;   // starts in km/h, as v3 displayed
    // v5: peak speed of the current run, with the time and distance from the start of the run to where it was first reached.
    double maxKmh = -1, maxT = -1, maxD = -1;
    // v5: 60 ft (18.288 m) launch time and speed there, timed like the 1/8 and 1/4 mile splits.
    double t60ft = -1, v60ft = -1;
    static constexpr double k60ft = 18.288;
    static constexpr double kDist[3] = {201.168, 402.336, 1609.344};
    void reset() { state = Armed; clock = 0; elapsed = 0; for (double& x : split) x = -1; for (double& x : trap) x = -1; maxKmh = maxT = maxD = -1; t60ft = v60ft = -1; }
    void update(const Telemetry& t, double dt, bool newEngine) {
        if (newEngine) { lastDist = t.distance; if (state == Running) state = Idle; maxKmh = maxT = maxD = -1; t60ft = v60ft = -1; }   // v5: a new vehicle starts with no peak yet
        const double dd = std::max(0.0, t.distance - lastDist); lastDist = t.distance;
        const double kmhPrev = lastKmh; lastKmh = t.kmh;
        if (state == Armed && t.kmh > 1.0) { state = Running; clock = 0; dist0 = t.distance - dd; }
        if (state != Running && state != Done) return;    // v5: keep watching the peak speed after the mile
        if (t.kmh < 0.5) return;                          // clock holds while the car is stopped mid-run
        const double prev = clock; clock += dt;
        if (state == Running) elapsed = clock;
        if (t.kmh > 5.0 && t.kmh > maxKmh + 0.05) { maxKmh = t.kmh; maxT = clock; maxD = t.distance - dist0; }
        const double target = mph ? 60 * 1.609344 : 100.0;
        if (split[0] < 0 && t.kmh >= target) { split[0] = clock; trap[0] = t.kmh; }
        const double d = t.distance - dist0;
        if (t60ft < 0 && d >= k60ft) {
            const double dPrev = d - dd;
            const double f = dd > 1e-9 ? clampd((k60ft - dPrev) / dd, 0, 1) : 1;
            t60ft = prev + f * dt;
            v60ft = kmhPrev + f * (t.kmh - kmhPrev);
        }
        for (int i = 0; i < 3; ++i)
            if (split[i + 1] < 0 && d >= kDist[i]) {
                const double dPrev = d - dd;
                const double f = dd > 1e-9 ? clampd((kDist[i] - dPrev) / dd, 0, 1) : 1;
                split[i + 1] = prev + f * dt;
                trap[i + 1] = kmhPrev + f * (t.kmh - kmhPrev);
            }
        if (split[3] >= 0 && state == Running) state = Done;
    }
};

// Parts build: cabin-mode bass boost, scaled by engine size. 0 at or below 3.0 L (small engines, bikes,
// Fart Engine), full at 6.2 L and above. Aircraft have no cabin, so they get none.
static double cabinBassFor(const EngineSpec& s) {
    if (s.propeller) return 0;
    return clampd((s.litres - 3.0) / (6.2 - 3.0), 0.0, 1.0);
}

static int runInteractive() {
    const std::vector<EngineSpec> specs = makeEngines();
    Studio studio;

    // The audio thread owns the running engine. The screen thread hands it commands.
    std::mutex mx;                                       // protects the block below, held only briefly
    std::unique_ptr<Engine> incoming, outgoing;
    int cmdShift = 0; bool cmdIgnition = false, cmdAuto = false; int cmdExhaust = 0;
    bool cmdParts = false; Parts cmdPartsVal;                  // parts menu: new parts for the running engine
    std::vector<Parts> engineParts(specs.size());              // each engine keeps its own fitted parts
    Telemetry shown; std::vector<float> recorded; bool recording = false;
    std::atomic<double> thrCmd{0}, brakeCmd{0}, clutchCmd{0}, cpu{0};
    std::atomic<bool> handCmd{false};
    std::atomic<bool> menuPause{false};   // v3: parts menu open, pedals and auto-drive pause
    std::atomic<bool> autoOn{false}, autoGear{false}, traction{true}, tooFast{false};
    std::atomic<bool> absOn{true};

    int current = 0;
    auto running = std::make_unique<Engine>(specs[0]);
    running->start();
    studio.cabinBass = cabinBassFor(specs[current]);
    AutoDriver driver;
    double level = 0;

    FillFn fill = [&](float* out, int frames) {
        const auto t0 = std::chrono::steady_clock::now();
        std::unique_ptr<Engine> next;
        {
            std::lock_guard<std::mutex> l(mx);
            if (incoming && !outgoing) next = std::move(incoming);
            if (cmdShift) { if (running->userShift(cmdShift) == Engine::Shift::TooFast) tooFast = true; cmdShift = 0; }
            if (cmdIgnition) { running->toggleIgnition(); cmdIgnition = false; }
            if (cmdExhaust) { for (int c = 0; c < cmdExhaust; ++c) running->cycleExhaust(); cmdExhaust = 0; }
            if (cmdParts) { running->applyParts(cmdPartsVal); cmdParts = false; }
            if (cmdAuto) { cmdAuto = false; driver.reset(); if (!autoOn) running->neutral(); }
        }
        if (menuPause) { running->setThrottle(0); running->setBrake(0); }
        else if (autoOn) driver.drive(*running, frames / static_cast<double>(RATE));
        else { running->setThrottle(thrCmd); running->setBrake(brakeCmd); running->setClutch(clutchCmd); running->setAutomatic(autoGear); }
        running->setTraction(traction);
        running->setAbs(absOn);
        running->setHandbrake(handCmd);

        if (next) {                                       // fade the old engine out, the new one in
            studio.render(*running, out, frames, 1, 0);
            driver.reset();
            std::swap(running, next);
            std::lock_guard<std::mutex> l(mx);
            outgoing = std::move(next);                   // freed by the screen thread
            level = 0;
        } else {
            const double to = std::min(1.0, level + 0.12);
            studio.render(*running, out, frames, level, to); level = to;
        }
        const double used = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        cpu = cpu * 0.95 + 0.05 * used / (frames / static_cast<double>(RATE));
        std::lock_guard<std::mutex> l(mx);
        shown = running->telemetry();
        if (recording) recorded.insert(recorded.end(), out, out + frames * 2);
    };

    AudioOut audio; std::string err;
    if (!audio.start(fill, err)) {
        std::fprintf(stderr, "Live sound is not available: %s.\n"
                             "You can still write sound files, for example:\n"
                             "    firing-order --render 1 muscle_v8.wav 30\n", err.c_str());
        return 1;
    }

#if defined(_WIN32)
    Gamepad pad; g_padForExit = &pad; SetConsoleCtrlHandler(padCtrlHandler, TRUE);
    bool rumbleOn = true, padWasConnected = false;
    unsigned padPrev = 0; double padRepeat = 0; int padRepeatDir = 0;
#endif
    Console con; WavWriter wav; std::string note; int recCount = 0;
    double latched = 0, blip = 0; unsigned frame = 0;
    auto last = std::chrono::steady_clock::now(), start = last;
    double noteUntil = 0;
    RaceTimers race; int raceEngine = current;
    bool menuOpen = false; int menuRow = 0;
    // v3 ratio editor (inside the parts menu)
    bool ratioEdit = false; int ratioRow = 0;
    // v3 dyno and session bests
    DynoResult dyno; bool dynoShown = false; int dynoEngine = -1; Parts dynoParts;
    bool bestsShown = false;
    struct SetupBest { int engine; Parts parts; double best[4] = {-1, -1, -1, -1}; double trap[4] = {-1, -1, -1, -1};
                       double maxKmh = -1, maxT = -1, maxD = -1; double t60ft = -1, v60ft = -1; };   // v5: highest peak speed, with that run's time and distance to it
    std::vector<SetupBest> sessionBests;
    Parts runParts; int runEngine = -1; RaceTimers::State racePrevState = RaceTimers::Idle;      // session only: lives as long as this program runs
    auto fittedGears = [&](int eng) { const Parts& q = engineParts[eng]; return specs[eng].propeller ? 1 : gboxGearCount(q.gbox, specs[eng].gears); };
    auto sendParts = [&]() { std::lock_guard<std::mutex> l(mx); cmdPartsVal = engineParts[current]; cmdParts = true; };

    while (!g_quit) {
        const auto now = std::chrono::steady_clock::now();
        const double dt = std::chrono::duration<double>(now - last).count(), T = std::chrono::duration<double>(now - start).count();
        last = now; blip -= dt;
        auto say = [&](const std::string& s) { note = s; noteUntil = T + 4; };

        int want = current;
        con.menuNav = menuOpen;
        std::vector<int> pressed = con.poll();
#if defined(_WIN32)
        // ---- controller -> the same key codes the keyboard produces ----------
        const PadSample ps = pad.sample();
        double padGas = 0, padBrake = 0; bool padClutch = false, padHand = false;
        if (ps.connected) {
            if (!padWasConnected) { padWasConnected = true; say("Controller connected: RT gas, LT brake, LB/RB gear down/up, D-pad up ABS on/off, D-pad down timers, A e-brake, R3 ignition, Back parts menu"); }
            const unsigned edge = ps.buttons & ~padPrev;
            auto btn = [&](unsigned b) { return (edge & b) != 0; };
            if (btn(0x0001)) pressed.push_back(menuOpen ? KUp : 1100);   // D-pad up: ABS on/off; menu up while the parts menu is open
            if (btn(0x0002)) pressed.push_back(menuOpen ? KDown : 'y');  // D-pad down: reset race timers; menu down while the parts menu is open
            if (btn(0x0100)) pressed.push_back('z');                 // LB: gear down
            if (btn(0x0200)) pressed.push_back('x');                 // RB: gear up
            if (btn(0x8000)) pressed.push_back('g');                 // Y: manual/automatic gearbox
            if (btn(0x2000)) pressed.push_back('t');                 // B: traction control
            if (btn(0x0040)) pressed.push_back('c');                 // L3 (left stick click): microphone
            if (btn(0x0080)) pressed.push_back('e');                 // R3 (right stick click): ignition
            if (btn(0x0020)) pressed.push_back('m');                 // v5: Back/View opens/closes the parts menu (auto-drive stays on keyboard A)
            if (btn(0x0010)) { rumbleOn = !rumbleOn; say(rumbleOn ? "Controller rumble on" : "Controller rumble off"); }   // Start/Menu
            int dir = (ps.buttons & 0x0008) || ps.lx > 0.6 ? 1 : (ps.buttons & 0x0004) || ps.lx < -0.6 ? -1 : 0;
            if (dir != padRepeatDir) { padRepeatDir = dir; padRepeat = 0.45; if (dir) pressed.push_back(dir > 0 ? KRight : KLeft); }
            else if (dir && (padRepeat -= dt) <= 0) { padRepeat = 0.22; pressed.push_back(dir > 0 ? KRight : KLeft); }
            int vol = ps.ry > 0.5 ? 1 : ps.ry < -0.5 ? -1 : 0;   // right stick up/down: volume (was D-pad up/down)
            static int volPrev = 0; static double volRepeat = 0;
            if (vol != volPrev) { volPrev = vol; volRepeat = 0.4; if (vol) pressed.push_back(vol > 0 ? '+' : '-'); }
            else if (vol && (volRepeat -= dt) <= 0) { volRepeat = 0.15; pressed.push_back(vol > 0 ? '+' : '-'); }
            padGas = ps.rt; padBrake = ps.lt; padClutch = (ps.buttons & 0x4000) != 0;   // X: clutch
            padHand = (ps.buttons & 0x1000) != 0;                                                // A (held): e-brake
            if ((edge & 0x30000) && autoOn) { autoOn = false; say("Auto-drive off, you have the pedals"); latched = 0; }
            if (edge & 0x30000) latched = 0;
        } else if (padWasConnected) { padWasConnected = false; say("Controller disconnected"); }
        padPrev = ps.connected ? ps.buttons : 0;
#endif
        for (int k : pressed) {
            if (k >= 'A' && k <= 'Z') k += 32;
            if (menuOpen) {
                // v3: while the parts menu is open every arrow belongs to the menu. Up/Down (and W/S) move the
                // selection, Left/Right (and A/D, [ ]) change the highlighted part. Gas and brake are suspended.
                Parts& p = engineParts[current];
                const int nRows = 10;                                  // 8 parts + gear ratios + reset
                auto choices = [&](int row) { return row == 0 ? kNExhChoices : row == 1 ? 4 : row == 2 ? kNBoost + 1 : row == 3 ? kNSpool + 1 : row == 4 ? 4 : row == 5 ? 3 : row == 6 ? 5 : row == 7 ? kNGboxOrder : 1; };
                // gearbox choices: 0 stock, 1 two-stage, 2..6 = 3..7 speeds
                auto get = [&](int row) { return row == 0 ? p.exh + 1 : row == 1 ? p.fi + 1 : row == 2 ? p.boost + 1 : row == 3 ? p.spool + 1 : row == 4 ? p.bov + 1 : row == 5 ? p.wg + 1 : row == 6 ? p.tyre + 1 : gboxIndex(p.gbox); };
                auto set = [&](int row, int v) { if (row == 0) p.exh = v - 1; else if (row == 1) p.fi = v - 1; else if (row == 2) p.boost = v - 1; else if (row == 3) p.spool = v - 1; else if (row == 4) p.bov = v - 1; else if (row == 5) p.wg = v - 1; else if (row == 6) p.tyre = v - 1; else if (row == 7) { p.gbox = kGboxOrder[std::min(std::max(v, 0), kNGboxOrder - 1)]; p.resetRatios(); } };
                const bool up = k == KUp || k == 'w' || k == 'k' || k == '.';
                const bool dn = k == KDown || k == 's' || k == 'j' || k == ',';
                const bool lf = k == KLeft || k == 'a' || k == '[';
                const bool rt = k == KRight || k == 'd' || k == ']';
                const int ng = fittedGears(current);
                const int nRatioRows = specs[current].propeller ? 1 : ng + 3;   // preset, final drive, gears, back
                if (ratioEdit) {
                    if (k == 27 || k == 13) { ratioEdit = false; continue; }
                    if (k == 'm') { ratioEdit = false; menuOpen = false; say("Parts menu closed"); continue; }
                    if (dn) { ratioRow = (ratioRow + 1) % nRatioRows; continue; }
                    if (up) { ratioRow = (ratioRow + nRatioRows - 1) % nRatioRows; continue; }
                    if (lf || rt) {
                        const double f = rt ? 1.02 : 1 / 1.02;
                        if (specs[current].propeller || ratioRow == nRatioRows - 1) { if (rt || lf) ratioEdit = false; }
                        else if (ratioRow == 0) {
                            // v5: gearing preset. Starts from the matching preset, or from Stock when custom.
                            int pr = gearPresetMatch(p, ng); if (pr < 0) pr = 0;
                            pr = (pr + (rt ? 1 : -1) + kNGearPresets) % kNGearPresets;
                            for (int g = 1; g <= 18; ++g) p.gearMul[g] = gearPresetMul(pr, g, ng);
                        }
                        else if (ratioRow == 1) p.finalMul = clampd(p.finalMul * f, 0.5, 2.0);
                        else p.gearMul[ratioRow - 1] = clampd(p.gearMul[ratioRow - 1] * f, 0.5, 2.0);
                        sendParts();
                        continue;
                    }
                    if (k == 'n' || k == 'p') { ratioRow = 0; }
                    else if (k != 'q' && k != 3) continue;
                } else {
                if (k == 'm' || k == 27 || k == 13) { menuOpen = false; say("Parts menu closed"); continue; }
                if (dn) { menuRow = (menuRow + 1) % nRows; continue; }
                if (up) { menuRow = (menuRow + nRows - 1) % nRows; continue; }
                if (menuRow == 8 && (rt || lf || k == ' ')) { ratioEdit = true; ratioRow = 0; continue; }
                if (lf || rt) {
                    const int d = rt ? 1 : -1;
                    if (menuRow == 9) { p = Parts{}; say("Parts back to stock for " + specs[current].name); }
                    else if (menuRow < 8) { const int n = choices(menuRow); set(menuRow, (get(menuRow) + d + n) % n); }
                    sendParts();
                    continue;
                }
                if (k == 'n' || k == 'p') { /* engine change: allowed, menu follows the new engine */ }
                else if (k != 'q' && k != 3) continue;                // swallow other keys while the menu is open
                }
            }
            if (k == 'q' || k == 3) g_quit = true;
            else if (k == 'w' || k == 's') { if (autoOn) { autoOn = false; say("Auto-drive off, you have the pedals"); } latched = 0; }
            else if (k >= '0' && k <= '9') { latched = k == '0' ? 0 : (k - '0') / 9.0; autoOn = false; }
            else if (k == ' ') { blip = 0.22; autoOn = false; }
            else if (k == KRight || k == 'n') want = (current + 1) % static_cast<int>(specs.size());
            else if (k == KLeft || k == 'p')  want = (current + static_cast<int>(specs.size()) - 1) % static_cast<int>(specs.size());
            else if (k == 'x') { std::lock_guard<std::mutex> l(mx); cmdShift = 1; }
            else if (k == 'z') { std::lock_guard<std::mutex> l(mx); cmdShift = -1; }
            else if (k == 'e') { std::lock_guard<std::mutex> l(mx); cmdIgnition = true; }
            else if (k == 'a') { autoOn = !autoOn; std::lock_guard<std::mutex> l(mx); cmdAuto = true; }
            else if (k == 'g') { autoGear = !autoGear; say(autoGear ? "Automatic gearbox: just use the gas and brake" : 
#if defined(_WIN32)
                                     padWasConnected ? "Manual gearbox: LB shifts down, RB shifts up" :
#endif
                                     "Manual gearbox: X shifts up, Z shifts down"); }
            else if (k == 't') { traction = !traction; say(traction ? "Traction control on" : "Traction control off: expect wheelspin"); }
            else if (k == 'y') {
                double sp; { std::lock_guard<std::mutex> l(mx); sp = shown.kmh; }
                if (sp < 1.0) { race.reset(); say("Race timers reset: they start when the car moves"); }
                else say("Stop the car to reset the race timers (Y)");
            }
            else if (k == 1100) { absOn = !absOn; say(absOn ? "ABS on" : "ABS off: hard braking can lock the wheels"); }
            else if (k == 'u') { race.mph = !race.mph; say(race.mph ? "Speed in mph" : "Speed in km/h"); }
            else if (k == 'c') studio.mic = (studio.mic + 1) % 3;
            else if (k == 'm') { menuOpen = true; menuRow = 0; ratioEdit = false; con.menuNav = true; say("Parts menu: Up/Down or W/S pick a part, Left/Right or A/D change it, M closes"); }
            else if (k == 'd') {
                if (dynoShown && dynoEngine == current && dynoParts.sameSetup(engineParts[current])) { dynoShown = false; say("Dyno closed"); }
                else { dyno = runDyno(specs[current], engineParts[current]); dynoEngine = current; dynoParts = engineParts[current]; dynoShown = true; bestsShown = false;
                       say("Dyno: " + specs[current].name); }
            }
            else if (k == 'b') { bestsShown = !bestsShown; if (bestsShown) dynoShown = false; say(bestsShown ? "Session bests" : "Session bests hidden"); }
            else if (k == '+' || k == '=') studio.volume = std::min(1.5, studio.volume + 0.1);
            else if (k == '-') studio.volume = std::max(0.0, studio.volume - 0.1);
            else if (k == 'r') {
                if (!wav.active()) {
                    std::string name;
                    do { name = "engine_recording_" + std::to_string(++recCount) + ".wav"; FILE* f = std::fopen(name.c_str(), "rb"); if (!f) break; std::fclose(f); } while (true);
                    if (wav.open(name)) { std::lock_guard<std::mutex> l(mx); recorded.clear(); recording = true; say("Recording to " + name); }
                    else say("Could not create a file in this folder");
                } else {
                    std::vector<float> rest; { std::lock_guard<std::mutex> l(mx); recording = false; rest.swap(recorded); }
                    wav.write(rest.data(), rest.size()); wav.close(); say("Recording saved: engine_recording_" + std::to_string(recCount) + ".wav");
                }
            }
        }
        if (want != current) {
            current = want; latched = 0;
            studio.cabinBass = cabinBassFor(specs[current]);
            auto e = std::make_unique<Engine>(specs[current]); e->applyParts(engineParts[current]); e->start();
            std::lock_guard<std::mutex> l(mx); incoming = std::move(e);
        }
        thrCmd = std::max({throttleCurve(con.gasLevel()), throttleCurve(latched), blip > 0 ? 0.85 : 0.0});
        brakeCmd = con.braking ? 1.0 : 0.0;   // full brake: into wheel-lock territory, ABS cycles
        const bool menuHold = menuOpen;
        menuPause = menuOpen;
        clutchCmd = con.clutch ? 1.0 : 0.0;
        handCmd = con.handbrake;
#if defined(_WIN32)
        thrCmd = std::max(thrCmd.load(), throttleCurve(padGas));
        brakeCmd = std::max(brakeCmd.load(), padBrake);
        if (padClutch) clutchCmd = 1.0;
        if (padHand) handCmd = true;
#endif
        if (menuHold) { thrCmd = 0.0; brakeCmd = 0.0; }     // v3: gas and brake pause while the parts menu is open
        if (tooFast.exchange(false)) say("Too fast for that gear: it would over-rev the engine");

        Telemetry t; std::vector<float> rec; std::unique_ptr<Engine> dead; bool isRec;
        { std::lock_guard<std::mutex> l(mx); t = shown; rec.swap(recorded); dead = std::move(outgoing); isRec = recording; }
        dead.reset();
        race.update(t, dt, current != raceEngine); raceEngine = current;
        // v3: the setup a run belongs to is the one fitted when the clock starts, so changing parts
        // after a run does not copy that run's times onto the new setup.
        if (race.state == RaceTimers::Running && racePrevState != RaceTimers::Running) { runParts = engineParts[current]; runEngine = current; }
        racePrevState = race.state;
        if (current == raceEngine && race.state != RaceTimers::Armed && runEngine == current) {
            // v3: session bests per vehicle and per setup. Any parts or ratio change is a different setup.
            const Parts& bp = runParts;
            SetupBest* sb = nullptr;
            for (auto& x : sessionBests) if (x.engine == current && x.parts.sameSetup(bp)) { sb = &x; break; }
            if (!sb) { sessionBests.push_back(SetupBest{}); sb = &sessionBests.back(); sb->engine = current; sb->parts = bp; }
            if (race.t60ft >= 0 && (sb->t60ft < 0 || race.t60ft < sb->t60ft)) { sb->t60ft = race.t60ft; sb->v60ft = race.v60ft; }
            for (int i = 0; i < 4; ++i)
                if (race.split[i] >= 0 && (sb->best[i] < 0 || race.split[i] < sb->best[i])) { sb->best[i] = race.split[i]; sb->trap[i] = race.trap[i]; }
            // v5: highest peak speed wins; on an equal peak (within 0.5 km/h) the quicker time to it wins.
            if (race.maxKmh > 0) {
                if (sb->maxKmh < 0 || race.maxKmh > sb->maxKmh) {               // higher peak (also the same run still climbing): take it with its time and distance
                    sb->maxKmh = race.maxKmh; sb->maxT = race.maxT; sb->maxD = race.maxD;
                } else if (race.maxKmh >= sb->maxKmh - 0.5 && race.maxT < sb->maxT) {   // same peak within 0.5 km/h: quicker to it wins
                    sb->maxT = race.maxT; sb->maxD = race.maxD;
                }
            }
        }
        if (menuOpen != con.menuNav) con.menuNav = menuOpen;
#if defined(_WIN32)
        pad.feed(t, current, rumbleOn);
#endif
        if (wav.active() && !rec.empty()) wav.write(rec.data(), rec.size());

        std::this_thread::sleep_for(std::chrono::milliseconds(8));          // read keys often, draw less often
        if (++frame % 4) continue;

        // ---- draw ------------------------------------------------------------
#if defined(_WIN32)
        const bool padShown = pad.sample().connected;
#else
        const bool padShown = false;
#endif
        const EngineSpec& s = specs[current];
        std::string o = "\x1b[H"; char line[320];
        auto put = [&](const std::string& x) { o += x + "\x1b[K\r\n"; };
        put("\x1b[1m  FIRING ORDER\x1b[0m\x1b[38;5;245m   simulated live, no samples\x1b[0m");
        const int rows = (static_cast<int>(specs.size()) + 1) / 2;
        for (int r = 0; r < rows; ++r) {
            std::string x = "  ";
            for (int c = 0; c < 2; ++c) {
                const int i = r + c * rows; if (i >= static_cast<int>(specs.size())) continue;
                std::snprintf(line, sizeof line, i == current ? "\x1b[48;5;25;97m %2d  %-28s\x1b[0m   " : "\x1b[38;5;250m %2d  %-28s\x1b[0m   ", i + 1, specs[i].name.c_str());
                x += line;
            }
            put(x);
        }
        put("");
        {
            // Parts build: the description shows the exhaust and forced induction actually fitted.
            // Read from this engine's stored parts, not the telemetry, which can still be the previous engine for a moment after a switch.
            const Parts& fp = engineParts[current];
            const Exh shownExh = fp.exh < 0 ? s.exh : static_cast<Exh>(std::min(fp.exh, 9));
            const Blown shownBlown = fp.fi < 0 ? s.blown : fp.fi == 0 ? Blown::None : fp.fi == 1 ? Blown::Turbo : Blown::Roots;
            double shownBoost = s.boostBar;
            if (fp.fi >= 0 && shownBlown != s.blown && shownBlown != Blown::None) shownBoost = shownBlown == Blown::Turbo ? 1.2 : 0.8;
            if (fp.boost >= 0) shownBoost = kBoostChoices[std::min(fp.boost, kNBoost - 1)];
            std::string desc = "  \x1b[38;5;245m" + s.blurb + "\x1b[0m   \x1b[38;5;245mexhaust\x1b[0m " + exhVoice(shownExh).name;
            desc += std::string("   \x1b[38;5;245minduction\x1b[0m ") + (shownBlown == Blown::None ? "none" : shownBlown == Blown::Turbo ? "turbo" : "supercharger");
            char bbuf[32]; std::snprintf(bbuf, sizeof bbuf, " %.1f bar", shownBoost);
            if (shownBlown != Blown::None) desc += bbuf;
            if (!s.propeller) {
                const char* tn[4] = {"drag slicks", "street tires", "race tires", "off-road tires"};
                desc += std::string("   \x1b[38;5;245mtires\x1b[0m ") + (fp.tyre < 0 ? "stock" : tn[std::min(fp.tyre, 3)]);
            }
            if (!s.propeller) desc += std::string("   \x1b[38;5;245mgearbox\x1b[0m ") + gboxShort(fp.gbox) + (fp.ratiosEdited() ? " (ratios edited)" : "");
            const bool modified = fp.gbox > 0 || fp.ratiosEdited() || (fp.exh >= 0 && shownExh != s.exh) || (fp.fi >= 0 && shownBlown != s.blown) || fp.boost >= 0 || fp.spool >= 0 || fp.bov >= 0 || fp.wg > 0 || fp.tyre >= 0;
            if (modified) desc += "   \x1b[38;5;214mmodified (M parts)\x1b[0m";
            else desc += "   \x1b[38;5;245m(M parts)\x1b[0m";
            put(desc);
        }
        const double scale = s.redline * 1.08;
        const bool shiftNow = t.gear > 0 && t.gear < s.gears && t.rpm > s.redline * 0.93;
        std::snprintf(line, sizeof line, "  \x1b[1m%6.0f\x1b[0m rpm  ", t.rpm);
        put(line + bar(t.rpm / scale, 54, 1 / 1.08 - 0.03) +
            (t.limiter ? " \x1b[1;38;5;196mLIMIT\x1b[0m" : shiftNow ? " \x1b[1;38;5;78m\u25B2 SHIFT\x1b[0m" : ""));
        std::snprintf(line, sizeof line, "  %+6.2f g    ", std::fabs(t.g) < 0.005 ? 0.0 : t.g);
        put(line + gMeter(t.g, 54));
        {
            // Brake bar: green up to the tyres' limit, amber/red past it (wheel-lock territory). The fill follows
            // the pressure the brakes actually get, so it dips each time ABS releases.
            std::string bb = bar(t.brakeApplied, 12, t.brakeLock);
            std::string tag = t.absActive ? " \x1b[1;38;5;214mABS\x1b[0m" : (t.brakeApplied > t.brakeLock ? " \x1b[38;5;214mlock\x1b[0m" : "");
            put("  gas   " + bar(t.throttle, 26) + "   brake " + bb + tag + "   clutch " + bar(1 - t.clutch, 8));
        }
        std::string g = s.propeller ? "prop" : (t.gear == 0 ? "N" : std::to_string(t.gear));
        std::snprintf(line, sizeof line, "  gear \x1b[1m%-4s\x1b[0m  %3.0f %-4s  %4.0f kW   %5.0f Nm   manifold %4.2f bar", g.c_str(), race.mph ? t.kmh / 1.609344 : t.kmh, race.mph ? "mph" : "km/h", t.kw, t.nm, t.map * 1.013);
        put(line);
        std::snprintf(line, sizeof line, "  \x1b[38;5;245mgearbox\x1b[0m %s   \x1b[38;5;245mtraction\x1b[0m %s   \x1b[38;5;245mmic\x1b[0m %s   \x1b[38;5;245mvolume\x1b[0m %.0f%%",
                      s.propeller ? "none" : (autoOn ? "auto-drive" : autoGear ? "automatic" : "manual"), traction ? "on" : "off", micName(studio.mic), studio.volume * 100);
        put(line);
        const char* doing = t.launch ? "\x1b[1;38;5;214mlaunch control: let go of the brake\x1b[0m"
                          : std::fabs(t.slip) > 0.3 && t.kmh > 1 ? (t.slip > 0 ? "\x1b[1;38;5;196mwheelspin\x1b[0m" : "\x1b[1;38;5;196mwheels locking\x1b[0m")
                          : t.hbLaunch ? "\x1b[1;38;5;214mpreload: let go of the e-brake to launch\x1b[0m"
                          : t.traction ? "\x1b[38;5;214mtraction control\x1b[0m"
                          : t.clutchSlip ? "\x1b[38;5;245mclutch slipping\x1b[0m" : "";
        std::snprintf(line, sizeof line, "  %s  %s  %s", t.running ? "\x1b[38;5;78mengine running\x1b[0m" : padShown ? "\x1b[38;5;214mengine off (R3 to start)\x1b[0m" : "\x1b[38;5;214mengine off (E to start)\x1b[0m",
                      isRec ? "\x1b[38;5;196m\u25CF recording\x1b[0m " : "", doing);
        put(line);
        {
            std::string tl = std::string("  \x1b[38;5;245mtimers\x1b[0m");
            const char* nm[4] = {race.mph ? "0-60mph" : "0-100kph", "1/8mi", "1/4mi", "1mi"};
            tl += "\x1b[38;5;245m s \x1b[0m";
            char b[128];
            {
                if (race.t60ft >= 0) std::snprintf(b, sizeof b, "\x1b[38;5;245m60ft\x1b[0m \x1b[1;38;5;78m%4.2f\xE2\x9C\x93\x1b[0m\x1b[38;5;250m@%2.0f\x1b[0m ", race.t60ft, race.mph ? race.v60ft / 1.609344 : race.v60ft);
                else if (race.state == RaceTimers::Running) std::snprintf(b, sizeof b, "\x1b[38;5;245m60ft\x1b[0m \x1b[1m%4.2f\x1b[0m   ", race.elapsed);
                else std::snprintf(b, sizeof b, "\x1b[38;5;245m60ft --.--\x1b[0m  ");
                tl += b;
            }
            for (int i = 0; i < 4; ++i) {
                if (race.split[i] >= 0 && (i == 1 || i == 2)) std::snprintf(b, sizeof b, "\x1b[38;5;245m%s\x1b[0m \x1b[1;38;5;78m%5.2f\xE2\x9C\x93\x1b[0m\x1b[38;5;250m@%3.0f\x1b[0m ", nm[i], race.split[i], race.mph ? race.trap[i] / 1.609344 : race.trap[i]);
                else if (race.split[i] >= 0) std::snprintf(b, sizeof b, "\x1b[38;5;245m%s\x1b[0m \x1b[1;38;5;78m%5.2f\xE2\x9C\x93\x1b[0m ", nm[i], race.split[i]);
                else if (race.state == RaceTimers::Running) std::snprintf(b, sizeof b, "\x1b[38;5;245m%s\x1b[0m \x1b[1m%5.2f\x1b[0m   ", nm[i], race.elapsed);
                else std::snprintf(b, sizeof b, "\x1b[38;5;245m%s --.--\x1b[0m   ", nm[i]);
                tl += b;
            }
            tl += race.state == RaceTimers::Armed ? "\x1b[38;5;214mready\x1b[0m" : race.state == RaceTimers::Idle ? "\x1b[38;5;245mY=reset\x1b[0m" : "";
            tl += race.mph ? "  \x1b[38;5;245m(@ mph)\x1b[0m" : "  \x1b[38;5;245m(@ km/h)\x1b[0m";
            put(tl);
            {
                // v5: peak speed of this run, and time and distance from the start of the run to where it was first reached.
                char b[200];
                if (race.maxKmh > 0) std::snprintf(b, sizeof b, "  \x1b[38;5;245mmax speed\x1b[0m \x1b[1;38;5;78m%.1f %s\x1b[0m   \x1b[38;5;245mreached after\x1b[0m %.2f s   \x1b[38;5;245mover\x1b[0m %.2f %s",
                    race.mph ? race.maxKmh / 1.609344 : race.maxKmh, race.mph ? "mph" : "km/h", race.maxT,
                    race.mph ? race.maxD / 1609.344 : race.maxD / 1000.0, race.mph ? "mi" : "km");
                else std::snprintf(b, sizeof b, "  \x1b[38;5;245mmax speed --.- %s   reached after --.-- s   over --.-- %s\x1b[0m", race.mph ? "mph" : "km/h", race.mph ? "mi" : "km");
                put(b);
            }
        }
        if (bestsShown) {
            const char* nm[4] = {race.mph ? "0-60mph" : "0-100kph", "1/8mi", "1/4mi", "1mi"};
            put("");
            put(std::string("  \x1b[1;38;5;214mSESSION BESTS\x1b[0m  ") + s.name + "   \x1b[38;5;245mthis session only; each parts setup keeps its own bests; B hides\x1b[0m");
            int shownN = 0;
            for (const auto& sb : sessionBests) {
                if (sb.engine != current) continue;
                bool any = sb.maxKmh > 0 || sb.t60ft >= 0; for (double v : sb.best) if (v >= 0) any = true;
                if (!any) continue;
                ++shownN;
                const Parts& q = sb.parts;
                std::string tag = q.any() ? "modified" : "stock";
                if (q.gbox > 0) tag += ", " + gboxShort(q.gbox);
                if (q.ratiosEdited()) tag += ", ratios edited";
                const bool cur = q.sameSetup(engineParts[current]);
                std::string x = cur ? "  \x1b[1m> " : "    ";
                char b[96]; std::snprintf(b, sizeof b, "setup %-2d %-28s", shownN, ("(" + tag + ")").c_str());
                x += b;
                if (sb.t60ft < 0) std::snprintf(b, sizeof b, "\x1b[38;5;245m60ft --.--\x1b[0m      ");
                else std::snprintf(b, sizeof b, "\x1b[38;5;245m60ft\x1b[0m %4.2f\x1b[38;5;250m@%2.0f\x1b[0m ", sb.t60ft, race.mph ? sb.v60ft / 1.609344 : sb.v60ft);
                x += b;
                for (int i = 0; i < 4; ++i) {
                    if (sb.best[i] < 0) std::snprintf(b, sizeof b, "\x1b[38;5;245m%s --.--\x1b[0m        ", nm[i]);
                    else if (i == 1 || i == 2) std::snprintf(b, sizeof b, "\x1b[38;5;245m%s\x1b[0m %5.2f\x1b[38;5;250m@%3.0f\x1b[0m ", nm[i], sb.best[i], race.mph ? sb.trap[i] / 1.609344 : sb.trap[i]);
                    else std::snprintf(b, sizeof b, "\x1b[38;5;245m%s\x1b[0m %5.2f       ", nm[i], sb.best[i]);
                    x += b;
                }
                if (sb.maxKmh > 0) {
                    char m[120];
                    std::snprintf(m, sizeof m, "  \x1b[38;5;245mmax\x1b[0m %.1f %s \x1b[38;5;245min\x1b[0m %.2f s \x1b[38;5;245mover\x1b[0m %.2f %s",
                                  race.mph ? sb.maxKmh / 1.609344 : sb.maxKmh, race.mph ? "mph" : "km/h", sb.maxT,
                                  race.mph ? sb.maxD / 1609.344 : sb.maxD / 1000.0, race.mph ? "mi" : "km");
                    x += m;
                }
                if (cur) x += "\x1b[0m \x1b[38;5;78mcurrent setup\x1b[0m";
                put(x);
            }
            if (!shownN) put("    \x1b[38;5;245mno finished splits yet for this vehicle\x1b[0m");
            put("");
        }
        if (dynoShown && dyno.valid) {
            char b[200];
            const bool stale = dynoEngine != current || !dynoParts.sameSetup(engineParts[current]);
            std::snprintf(b, sizeof b, "  \x1b[1;38;5;214mDYNO\x1b[0m  %s   peak \x1b[1m%.0f hp\x1b[0m at %.0f rpm   peak \x1b[1m%.0f Nm\x1b[0m (%.0f lb-ft) at %.0f rpm%s",
                          specs[std::max(0, dynoEngine)].name.c_str(), dyno.peakHp, dyno.peakHpRpm, dyno.peakNm, dyno.peakNm * 0.7376, dyno.peakNmRpm,
                          stale ? "  \x1b[38;5;214m(setup changed: press D again)\x1b[0m" : "  \x1b[38;5;245mD closes\x1b[0m");
            put("");
            put(b);
            double mx = 1; for (const auto& q : dyno.pts) mx = std::max(mx, std::max(q.hp, q.nm * 0.7376));
            const char* blocks[8] = {"\u2581", "\u2582", "\u2583", "\u2584", "\u2585", "\u2586", "\u2587", "\u2588"};
            std::string hp = "  \x1b[38;5;214mhp    \x1b[0m ", tq = "  \x1b[38;5;81mtorque\x1b[0m ";
            std::string rp;
            for (const auto& q : dyno.pts) {
                hp += blocks[std::min(7, (int)(q.hp / mx * 7.99))];
                tq += blocks[std::min(7, (int)(q.nm * 0.7376 / mx * 7.99))];
            }
            put(hp);
            put(tq);
            std::string axis = "         ";
            const bool slowAxis = dyno.pts.back().rpm < 1500; const double axisStep = slowAxis ? 100.0 : 1000.0;
            { std::string ax(dyno.pts.size(), ' ');
              for (int kr = 1; kr <= 20; ++kr) {
                const double target = kr * axisStep;
                if (target < dyno.pts.front().rpm - 1 || target > dyno.pts.back().rpm + 1) continue;
                size_t best = 0; for (size_t i = 1; i < dyno.pts.size(); ++i) if (std::fabs(dyno.pts[i].rpm - target) < std::fabs(dyno.pts[best].rpm - target)) best = i;
                const std::string lab = std::to_string(kr);
                if (best + lab.size() <= ax.size() && (best == 0 || ax[best - 1] == ' ')) ax.replace(best, lab.size(), lab);
              }
              axis += ax; }
            put("\x1b[38;5;245m" + axis + (slowAxis ? "  x100 rpm\x1b[0m" : "  x1000 rpm\x1b[0m"));
            if (specs[std::max(0, dynoEngine)].propeller) put("  \x1b[38;5;245mAircraft: engine crank power, propeller not fitted on the dyno.\x1b[0m");
            put("");
        }
#if defined(_WIN32)
        if (padShown) {                                                   // controller connected: show its buttons
            put("  \x1b[1mRT\x1b[0m gas  \x1b[1mLT\x1b[0m brake (ABS)  \x1b[1mX\x1b[0m clutch  \x1b[1mA\x1b[0m e-brake  \x1b[1mLB\x1b[0m/\x1b[1mRB\x1b[0m gear down/up  \x1b[1mD-pad \u2191\x1b[0m ABS on/off  \x1b[1mD-pad \u2193\x1b[0m timers");
            put("  \x1b[1mR3\x1b[0m ignition  \x1b[1mB\x1b[0m traction control  \x1b[1mY\x1b[0m manual/automatic  \x1b[1mL3\x1b[0m mic  \x1b[1mBack\x1b[0m parts menu");
            put("  \x1b[1mStart\x1b[0m rumble \x1b[1mR-stick \u2191/\u2193\x1b[0m vol \x1b[1m\u2190/\u2192\x1b[0m/\x1b[1mL-stick\x1b[0m eng \x1b[1mM\x1b[0m parts \x1b[1mU\x1b[0m units  \x1b[1mY\x1b[0m timers  \x1b[1mQ\x1b[0m quit");
        } else
#endif
        {
        put("  \x1b[1mW\x1b[0m/\u2191 gas  \x1b[1mS\x1b[0m/\u2193 brake  \x1b[1mV\x1b[0m clutch  \x1b[1mSpace\x1b[0m blip  \x1b[1m0-9\x1b[0m hold throttle  \x1b[1mX\x1b[0m/\x1b[1mZ\x1b[0m gear up/down");
        put("  \x1b[1mG\x1b[0m automatic gearbox  \x1b[1mT\x1b[0m traction control  \x1b[1mE\x1b[0m ignition  \x1b[1mA\x1b[0m auto-drive");
        put("  \x1b[1m\u2190 \u2192\x1b[0m engine  \x1b[1mC\x1b[0m mic  \x1b[1mH\x1b[0m e-brake  \x1b[1mR\x1b[0m rec \x1b[1m+/-\x1b[0m vol \x1b[1mU\x1b[0m mph/km/h  \x1b[1mY\x1b[0m reset timers  \x1b[1mM\x1b[0m parts  \x1b[1mD\x1b[0m dyno  \x1b[1mB\x1b[0m bests  \x1b[1mQ\x1b[0m quit");
        }
        if (menuOpen) {
            const Parts& p = engineParts[current];
            const EngineSpec& st = specs[current];
            auto exhName = [&](int v) -> std::string {
                if (v < 0) return std::string("stock (") + exhVoice(st.exh).name + ")";
                return exhVoice(static_cast<Exh>(std::min(v, 9))).name;
            };
            char bb[64];
            auto fiName = [&]() -> std::string {
                if (p.fi < 0) return std::string("stock (") + (st.blown == Blown::None ? "none" : st.blown == Blown::Turbo ? "turbo" : "supercharger") + ")";
                return p.fi == 0 ? "none" : p.fi == 1 ? "turbo" : "supercharger (Roots blower)";
            };
            const Blown effBlown = p.fi < 0 ? st.blown : p.fi == 0 ? Blown::None : p.fi == 1 ? Blown::Turbo : Blown::Roots;
            auto boostName = [&]() -> std::string {
                if (p.boost < 0) {
                    double b = st.boostBar;
                    if (p.fi >= 0 && effBlown != st.blown && effBlown != Blown::None) b = effBlown == Blown::Turbo ? 1.2 : 0.8;
                    if (effBlown == Blown::None) return "stock (no boost)";
                    std::snprintf(bb, sizeof bb, "stock (%.1f bar)", b); return bb;
                }
                std::snprintf(bb, sizeof bb, "%.1f bar", kBoostChoices[std::min(p.boost, kNBoost - 1)]); return bb;
            };
            auto spoolName = [&]() -> std::string {
                if (p.spool < 0) return "stock";
                const double v = kSpoolChoices[std::min(p.spool, kNSpool - 1)];
                std::snprintf(bb, sizeof bb, "%.1f  (%s)", v, v < 0.8 ? "quick small turbo" : v < 1.1 ? "quick" : v < 1.4 ? "medium" : v < 1.7 ? "big" : "big, lazy");
                return bb;
            };
            auto bovName = [&]() -> std::string {
                auto nm = [](Valve v) { return v == Valve::None ? "none" : v == Valve::BlowOff ? "blow-off valve (psshh)" : "flutter (surge)"; };
                if (p.bov < 0) return std::string("stock (") + nm(st.bov) + ")";
                return nm(p.bov == 0 ? Valve::None : p.bov == 1 ? Valve::BlowOff : Valve::Flutter);
            };
            const std::string wgStr = p.wg < 0 ? "stock (on)" : p.wg == 0 ? "off" : "on";
            const char* tyreNames[4] = {"drag slicks", "street tires", "race tires", "off-road tires"};
            char tbuf[80]; std::snprintf(tbuf, sizeof tbuf, "stock (%.2f g)", st.grip);
            const std::string tyreStr = st.propeller ? "n/a (aircraft)" : p.tyre < 0 ? tbuf : tyreNames[std::min(p.tyre, 3)];
            char gbuf[64]; std::snprintf(gbuf, sizeof gbuf, "stock (%d gears)", st.gears);
            const std::string gboxStr = st.propeller ? "n/a (aircraft)" : dragBoxFor(p.gbox) ? dragBoxFor(p.gbox)->name : (p.gbox >= 3 && p.gbox <= 7) ? std::to_string(p.gbox) + "-speed" + (p.gbox == st.gears ? " (stock count)" : "") : p.gbox == 10 ? "10-speed (Ford-style, overdrive top)" : p.gbox == 16 ? "16-speed (18-wheeler style)" : gbuf;
            std::string ratioStr;
            {
                const int ng = fittedGears(current);
                char c[64];
                if (st.propeller) ratioStr = "n/a (aircraft)";
                else { std::snprintf(c, sizeof c, "%d gears%s   Right/D to view and edit", ng, p.ratiosEdited() ? ", edited" : ""); ratioStr = c; }
            }
            const std::string vals[9] = {exhName(p.exh), fiName(), boostName(), spoolName(), bovName(), wgStr, tyreStr, gboxStr, ratioStr};
            const char* names[9] = {"Exhaust", "Forced induction", "Boost", "Turbo size (spool)", "Blow-off valve", "Wastegate sound", "Tires", "Gearbox", "Gear ratios"};
            put("");
            if (ratioEdit) {
                // ratio editor
                Engine probe(st); probe.applyParts(p);
                const int ng = fittedGears(current);
                put(std::string("  \x1b[1;38;5;214mGEAR RATIOS\x1b[0m  ") + st.name + "   \x1b[38;5;245moverall engine-to-wheel ratios (gear x final drive / tyre radius)\x1b[0m");
                if (st.propeller) put("     n/a (aircraft)");
                else {
                    const int nR = ng + 3;
                    for (int r = 0; r < nR; ++r) {
                        const bool sel = r == ratioRow;
                        std::string x = sel ? "  \x1b[48;5;25;97m > " : "     ";
                        char c[200];
                        if (r == 0) {
                            const int pr = gearPresetMatch(p, ng);
                            std::string pn = pr < 0 ? "Custom (edited)" : kGearPresets[pr].name;
                            std::snprintf(c, sizeof c, "%-20s < %-22s >   %s", "Gearing preset", pn.c_str(), pr < 0 ? "" : kGearPresets[pr].what);
                        }
                        else if (r == 1) std::snprintf(c, sizeof c, "%-20s < x%.3f >   (scales every gear)", "Final drive", p.finalMul);
                        else if (r <= ng + 1) std::snprintf(c, sizeof c, "Gear %-15d < %6.3f >   (x%.3f)", r - 1, probe.gearRatio(r - 1), p.gearMul[std::min(r - 1, 18)]);
                        else std::snprintf(c, sizeof c, "Back to parts");
                        x += c; if (sel) x += " \x1b[0m";
                        put(x);
                    }
                }
                put("  \x1b[1m\u2191\u2193\x1b[0m / \x1b[1mW\x1b[0m \x1b[1mS\x1b[0m / \x1b[1mK\x1b[0m \x1b[1mJ\x1b[0m pick   \x1b[1m\u2190\u2192\x1b[0m / \x1b[1mA\x1b[0m \x1b[1mD\x1b[0m / \x1b[1m[ ]\x1b[0m change by 2%   \x1b[1mEsc\x1b[0m/\x1b[1mEnter\x1b[0m back   \x1b[1mM\x1b[0m close");
            } else {
            put(std::string("  \x1b[1;38;5;214mPARTS MENU\x1b[0m  ") + st.name + (p.any() ? "  \x1b[38;5;214m(modified)\x1b[0m" : "  \x1b[38;5;245m(stock)\x1b[0m"));
            for (int r = 0; r < 10; ++r) {
                const bool sel = r == menuRow;
                std::string x = sel ? "  \x1b[48;5;25;97m > " : "     ";
                if (r < 9) {
                    std::snprintf(line, sizeof line, "%-20s < %-34s >", names[r], vals[r].c_str());
                    x += line;
                    if (r == 3 && effBlown != Blown::Turbo) x += "\x1b[0m\x1b[38;5;245m  (turbo only)";
                    if (r == 4 && effBlown != Blown::Turbo) x += "\x1b[0m\x1b[38;5;245m  (turbo only)";
                    if (r == 5 && effBlown != Blown::Turbo) x += "\x1b[0m\x1b[38;5;245m  (turbo only)";
                    if (r == 2 && effBlown == Blown::None) x += "\x1b[0m\x1b[38;5;245m  (needs a turbo or supercharger)";
                } else x += "Reset this engine to stock parts";
                if (sel) x += " \x1b[0m";
                put(x);
            }
            }
            if (!ratioEdit) put("  \x1b[1m\u2191\u2193\x1b[0m / \x1b[1mW\x1b[0m \x1b[1mS\x1b[0m / \x1b[1mK\x1b[0m \x1b[1mJ\x1b[0m pick   \x1b[1m\u2190\u2192\x1b[0m / \x1b[1mA\x1b[0m \x1b[1mD\x1b[0m / \x1b[1m[ ]\x1b[0m change   \x1b[1mM\x1b[0m/\x1b[1mEnter\x1b[0m/\x1b[1mEsc\x1b[0m close   (gas/brake pause while open; N/P change engine)");
            if (st.flap) put("  \x1b[38;5;245mThis engine's exhaust sound is its loose flap, so exhaust types do little here.\x1b[0m");
        }
        std::string warn = cpu > 0.9 ? "This computer cannot keep up; build with optimisation (-O2)" : "";
        o += "  \x1b[38;5;214m" + (T < noteUntil ? note : warn) + "\x1b[0m\x1b[K\x1b[J";
        screenWrite(o);
    }
    audio.stop();
#if defined(_WIN32)
    pad.stopAll();
#endif
    if (wav.active()) { wav.write(recorded.data(), recorded.size()); wav.close(); }
    return 0;
}

// =============================================================================
//  12. MAIN
// =============================================================================

// Runs every engine through a start, an idle and full throttle, and checks the results.
static int selfTest(const std::vector<EngineSpec>& specs) {
    int failed = 0;
    for (const EngineSpec& s : specs) {
        Engine e(s); Studio st; e.start();
        std::vector<float> buf(512 * 2);
        double idle = 0, top = 0, power = 0; int idleBlocks = 0; bool finite = true;
        const int perSecond = RATE / 512;
        for (int b = 0; b < 15 * perSecond; ++b) {
            if (b == 11 * perSecond) e.setThrottle(1);
            st.render(e, buf.data(), 512);
            if (b >= 7 * perSecond && b < 11 * perSecond) { idle += e.rpm(); ++idleBlocks; }
            if (b >= 11 * perSecond) for (float x : buf) power += static_cast<double>(x) * x;
            top = std::max(top, e.rpm());
            for (float x : buf) if (!std::isfinite(x) || std::fabs(x) > 1.0f) finite = false;
        }
        idle /= idleBlocks;
        const double rms = std::sqrt(power / (4.0 * perSecond * 512 * 2));
        const bool ok = finite && std::fabs(idle - s.idle) < 0.12 * s.idle && rms > 0.03
                        && top > s.redline * (s.propeller ? 0.80 : 0.95) && top < s.redline * 1.05;
        if (!ok) ++failed;
        std::printf("%-4s %-22s idle %5.0f (target %5.0f)   top %6.0f (redline %6.0f)   loudness %.2f\n",
                    ok ? "ok" : "FAIL", s.name.c_str(), idle, s.idle, top, s.redline, rms);
    }
    std::printf("%s\n", failed ? "Some engines failed." : "All engines passed.");
    return failed ? 1 : 0;
}

// Offline check of the controller rumble model: runs real engines through the simulation and
// writes the motor levels the model would send, 250 times a second, to CSV files.
static int rumbleSim(const std::vector<EngineSpec>& specs, const std::string& dir) {
    std::error_code ec; std::filesystem::create_directories(dir, ec);
    const int perSecond = RATE / 512;
    auto fname = [](std::string f) { for (char& c : f) if (c == ' ') c = '_'; return f; };
    std::FILE* sum = std::fopen((dir + "/summary.csv").c_str(), "w");
    std::fprintf(sum, "engine,phase,rpm,throttle,boost,low_mean,low_min,low_max,high_mean,high_min,high_max,beat_hz\n");
    for (size_t i = 0; i < specs.size(); ++i) {
        Engine e(specs[i]); Studio st; e.warmStart();
        RumbleModel rm;
        std::vector<float> buf(512 * 2);
        std::FILE* f = std::fopen((dir + "/" + fname(specs[i].name) + ".csv").c_str(), "w");
        std::fprintf(f, "t,phase,rpm,throttle,boost,low,high\n");
        struct Acc { double rpm = 0, thr = 0, boost = 0, lm = 0, hm = 0, lmin = 9, lmax = -9, hmin = 9, hmax = -9; int n = 0; std::vector<double> low; };
        Acc acc[4];
        double time = 0;
        // Free revving in neutral: phase 0 idle (8 s), 1 part throttle (8 s), 2 full throttle (8 s), 3 lift-off (3 s)
        e.neutral();
        for (int b = 0; b < 27 * perSecond; ++b) {
            const double ts = b / static_cast<double>(perSecond);
            if (b == 8 * perSecond) e.setThrottle(0.12);
            if (b == 16 * perSecond) e.setThrottle(1.0);
            if (b == 24 * perSecond) e.setThrottle(0.0);
            st.render(e, buf.data(), 512);
            const Telemetry t = e.telemetry();
            const RumbleOut o = rm.step(t, static_cast<int>(i), true, true, 512.0 / RATE);
            time += 512.0 / RATE;
            const int ph = b < 8 * perSecond ? 0 : (b < 16 * perSecond ? 1 : (b < 24 * perSecond ? 2 : 3));
            std::fprintf(f, "%.4f,%d,%.0f,%.3f,%.3f,%.4f,%.4f\n", time, ph, t.rpm, t.throttle, t.boost, o.low, o.high);
            const double inPhase = ts - (ph * 8);
            if (ph < 3 ? inPhase >= 4.0 : inPhase >= 0.4) {
                Acc& a = acc[ph]; a.rpm += t.rpm; a.thr += t.throttle; a.boost += t.boost; a.lm += o.low; a.hm += o.high;
                a.lmin = std::min(a.lmin, o.low); a.lmax = std::max(a.lmax, o.low); a.hmin = std::min(a.hmin, o.high); a.hmax = std::max(a.hmax, o.high);
                a.low.push_back(o.low); ++a.n;
            }
        }
        std::fclose(f);
        const char* pn[4] = {"idle", "part", "full", "lift"};
        for (int ph = 0; ph < 4; ++ph) {
            Acc& a = acc[ph]; const int n = std::max(1, a.n);
            // beat rate: strongest modulation between 1.5 and 30 Hz in the low motor
            double bestF = 0, bestP = 0, total = 0;
            const int N = static_cast<int>(a.low.size());
            const double mean = a.lm / n, fs = RATE / 512.0;
            for (double fr = 1.5; fr <= 30.0; fr += 0.25) {
                double re = 0, im = 0;
                for (int k = 0; k < N; ++k) { const double w = 0.5 - 0.5 * std::cos(2 * PI * k / std::max(1, N - 1)); const double v = (a.low[k] - mean) * w; re += v * std::cos(2 * PI * fr * k / fs); im += v * std::sin(2 * PI * fr * k / fs); }
                const double p = re * re + im * im; total += p;
                if (p > bestP) { bestP = p; bestF = fr; }
            }
            std::fprintf(sum, "%s,%s,%.0f,%.2f,%.2f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f\n", specs[i].name.c_str(), pn[ph],
                         a.rpm / n, a.thr / n, a.boost / n, a.lm / n, a.lmin, a.lmax, a.hm / n, a.hmin, a.hmax, bestF);
        }
    }
    std::fclose(sum);
    std::printf("Wrote rumble traces to %s\n", dir.c_str());
    return 0;
}

static int usage(int code) {
    std::puts("firing-order                                   live, interactive\n"
              "firing-order --list                            list the engines\n"
              "firing-order --render <n> <file.wav> [sec] [mic]    write one engine (mic: 0 outside, 1 engine bay, 2 cabin)\n"
              "firing-order --render-all <folder> [sec]       write every engine\n"
              "firing-order --test                            check every engine on this computer\n"
              "firing-order --version");
    return code;
}

int main(int argc, char** argv) {
    flushDenormals();
#if defined(_WIN32)
    SetConsoleOutputCP(65001);
#else
    signal(SIGINT, [](int) { g_quit = true; }); signal(SIGTERM, [](int) { g_quit = true; });
#endif
    if (argc < 2) return runInteractive();
    const std::string cmd = argv[1];
    const auto specs = makeEngines();
    if (cmd == "--list") {
        for (size_t i = 0; i < specs.size(); ++i) std::printf("%2zu  %-22s %s\n", i + 1, specs[i].name.c_str(), specs[i].blurb.c_str());
        return 0;
    }
    if ((cmd == "--render" || cmd == "--trace") && argc >= 4) {
        const int n = std::atoi(argv[2]);
        if (n < 1 || n > static_cast<int>(specs.size())) { std::fprintf(stderr, "Engine number must be 1 to %zu\n", specs.size()); return 1; }
        const double sec = argc > 4 ? clampd(std::atof(argv[4]), 0.5, 3600) : 30;
        const int mic = argc > 5 ? static_cast<int>(clampd(std::atoi(argv[5]), 0, 2)) : 0;
        return renderFile(specs[n - 1], argv[3], sec, mic, cmd == "--trace") ? 0 : 1;
    }
    if (cmd == "--render-all" && argc >= 3) {
        std::error_code ec; std::filesystem::create_directories(argv[2], ec);     // a failure shows up when writing
        const double sec = argc > 3 ? clampd(std::atof(argv[3]), 0.5, 3600) : 30;
        for (size_t i = 0; i < specs.size(); ++i) {
            char num[24]; std::snprintf(num, sizeof num, "%02d_", static_cast<int>(i + 1));
            std::string f = specs[i].name; for (char& c : f) if (c == ' ') c = '_';
            if (!renderFile(specs[i], std::string(argv[2]) + "/" + num + f + ".wav", sec)) return 1;
        }
        return 0;
    }
    if (cmd == "--test") return selfTest(specs);
    if (cmd == "--rumble-sim" && argc >= 3) return rumbleSim(specs, argv[2]);
    if (cmd == "--version") { std::puts("firing-order 1.1.0"); return 0; }
    return usage(cmd == "--help" || cmd == "-h" ? 0 : 1);
}
