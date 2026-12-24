# Firing Order (parts-v6)

Nineteen engines you can drive from your terminal. Every sound is simulated live in C++, with no audio samples and no third-party libraries.

This is [SanDiegoDude](https://github.com/SanDiegoDude/firing-order)'s fork of [Meenic/firing-order](https://github.com/Meenic/firing-order). The original engines and physics belong to Meenic (MIT). This **parts-v6** build adds a parts menu, Xbox-style controller and rumble on Windows, race timers (including 60 ft), launch hold, ABS, gearboxes and gearing presets, cabin bass, tires, a throttle curve, real vehicle drag and gearing on most cars and bikes, and drag-racing transmissions.

![The dashboard with the Exotic V10 at 8,400 rpm](media/screenshot.png)

**[Watch the demo with sound](media/demo.mp4)** (68 seconds) — upstream demo of the original simulator.

**Windows, no compiler:** download `firing-order-parts-v6-windows.zip` from [Releases](https://github.com/SanDiegoDude/firing-order/releases). SHA-256 of `firing-order-parts-v6.exe` is `4da4cd5432f2a2a00690a8ec7ec64752319f816d10ecce35502456de0a413111`.

## How it makes sound

The program simulates each engine 96,000 times a second, and the sound comes out of that:

- Every cylinder has a volume, pressure, temperature and gas mass.
- Valves open by crank angle, and gas flows through them.
- Fuel burns and pushes the piston, which turns the crankshaft.
- Pressure waves run through the headers, mufflers and tailpipes and bounce off every joint.
- A clutch, gearbox, tyres and car set the load on the engine.

So the V8 burble comes from its firing order, and the boxer rumble from headers of unequal length. The physics is simplified: it aims for believable sound, not engineering accuracy. On most cars and bikes, mass, drag, rolling resistance and gearing follow a real vehicle of that kind.

## The engines

| | |
|---|---|
| **V engines** | Muscle V8, Supercharged V8, Flat-plane V8, Exotic V10, Grand Tourer V12, Grand Prix V10 |
| **Sixes, fives and fours** | Air-cooled Flat-six, Turbo Straight-six, Rally Five-cylinder, Hot Hatch Four, Boxer Four Turbo |
| **Bikes and oddballs** | Twin-rotor Rotary, Cruiser V-twin, Superbike Four, Two-stroke Dirt Bike, Fart Engine |
| **Heavy and airborne** | Semi-truck Diesel, Radial Aircraft, Fighter-plane V12 |

## Build

It is one source file. Keep optimisation on. An unoptimised build may be too slow for live sound.

With CMake, on any system:

```sh
cmake -S . -B build
cmake --build build --config Release
```

CMake puts the program in `build/`, or in `build\Release\` with Visual Studio.

Or compile the file directly:

```sh
# Linux
g++ -O2 -std=c++17 firing-order.cpp -o firing-order -pthread -ldl

# macOS
clang++ -O2 -std=c++17 firing-order.cpp -o firing-order -framework AudioToolbox

# Windows (Visual Studio developer prompt)
cl /O2 /std:c++17 /EHsc /utf-8 firing-order.cpp

# Windows (MinGW)
g++ -O2 -std=c++17 firing-order.cpp -o firing-order.exe -static -lwinmm
```

Then run `./firing-order` (or `firing-order` / `firing-order-parts-v6.exe` on Windows) in the program's folder. The terminal must be at least 80 x 24.

**On Linux and macOS**, use a terminal that reports key releases, such as kitty, Ghostty or foot. WezTerm can too, once you set [`config.enable_kitty_keyboard = true`](https://wezterm.org/config/lua/config/enable_kitty_keyboard.html). Others work, but the pedals are less precise and you can't hold two at once, so there is no launch control. Windows always gets real key-up events.

Xbox-style controller support is **Windows only** (XInput, loaded at run time). Keyboard still works if no pad is connected.

## Drive

Bindings below are from this source, not the upstream README.

### Keyboard

| Key | Action | Key | Action |
|---|---|---|---|
| `W` / `↑` | Gas | `←` `→` or `P` / `N` | Previous / next engine |
| `S` / `↓` | Brake | `G` | Automatic gearbox |
| `X` / `Z` | Gear up / down | `T` | Traction control |
| `V` | Clutch (hold) | `C` | Microphone: outside, engine bay, cabin |
| `H` | E-brake (hold) | `A` | Auto-drive |
| `Space` | Blip the throttle | `U` | Speed in mph or km/h |
| `0`–`9` | Hold a throttle position | `Y` | Reset race timers (car must be stopped) |
| `E` | Ignition | `M` | Parts menu |
| `R` | Record to a WAV file | `D` | Dyno (press again to close) |
| `+` `-` | Volume | `B` | Session bests |
| `Q` | Quit | | |

**Launch control:** in first gear, hold the brake and the gas together (pedal past about 3/4), then let go of the brake. Most of the cars and bikes have it. In automatic, you can also hold the e-brake at a stop and let go of it to launch.

**ABS** is on by default. Hard braking pulses the brakes so the wheels do not lock. There is no keyboard toggle; on Windows, D-pad up on a controller turns it off and on.

**Race timers** (60 ft, 0–100 km/h or 0–60 mph, 1/8, 1/4, 1 mile, plus peak speed with time and distance to it) start when the car moves after you reset them with `Y` while stopped.

**The g-meter** fills to the right when the car speeds up and to the left when it brakes.

### Controller (Windows, Xbox-style)

Shown on the dashboard when a pad is connected. Rumble follows the engine.

| Control | Action | Control | Action |
|---|---|---|---|
| RT | Gas | LT | Brake (ABS) |
| X (hold) | Clutch | A (hold) | E-brake |
| LB / RB | Gear down / up | D-pad up | ABS on/off |
| D-pad down | Reset race timers (stopped) | Y | Manual / automatic gearbox |
| B | Traction control | R3 (right stick click) | Ignition |
| L3 (left stick click) | Microphone | Back / View | Parts menu |
| Start | Rumble on/off | Right stick up / down | Volume |
| D-pad left / right or left stick | Change engine | | |

Auto-drive stays on keyboard `A`. Touching the triggers takes the pedals back.

### Parts menu (`M`, or Back on a controller)

Gas and brake pause while it is open. Up/Down or `W`/`S` (also `K`/`J`) pick a row; Left/Right or `A`/`D` (also `[` `]`) change it. `M`, Enter or Esc closes. `N`/`P` still change engine.

Rows: exhaust, forced induction, boost, turbo size (spool), blow-off valve, wastegate sound, tires, gearbox, gear ratios, reset to stock.

**Exhaust types:** stock, default, stock silencers, street mufflers, turbo-back, glasspack / race can, straight pipe, open headers, two-stroke expansion chamber, aircraft stacks, short open pipe.

**Gearboxes:** stock, then drag boxes (Powerglide, Lencodrive, Lenco 3/4/5, Bruno+Lenco, B&J, TH400 lockup / 2-speed), then 3–7, 10 and 16 speeds.

On **Gear ratios**, Right/D opens the editor: gearing presets (stock, salt flats, highway, spirited, racing, drag race, hill climb / towing), final drive, and each gear (±2% per nudge). Esc/Enter goes back.

## Write sound files

```sh
./firing-order --list                       # numbered list of engines
./firing-order --render 6 v10.wav 30        # 30 seconds of engine 6
./firing-order --render-all sounds 30       # every engine
./firing-order --test                       # check every engine on this computer
./firing-order --version
```

`--render` also takes an optional mic: `0` outside, `1` engine bay, `2` cabin.

## Add your own engine

Copy an entry in `makeEngines()` in `firing-order.cpp` and change the numbers: firing order, displacement, pipe lengths, redline and so on. Loudness sets itself.

## How it was made

The original simulator was written for Meenic: Claude Opus 5.6 wrote and tested the code from prompts and feedback. It can't hear, so it tuned the sound by measuring it: harmonics, idle speed, rev times and noise.

This fork's parts-v6 driving features were built locally on top of that file.

## Licence

[MIT](LICENSE). Copyright (c) 2026 Meenic.
