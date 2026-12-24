# Firing Order (parts-v6)

[![Sizzle demo: it's just a vroom vroom simulator, but holy shit it's a fun one](media/sizzle-poster.png)](media/sizzle.mp4)

**[Watch the sizzle demo with sound](media/sizzle.mp4)** (60 seconds). It's just a vroom vroom simulator, but holy shit it's a fun one.

Twenty-two engines you can drive from your terminal. Every sound is simulated live in C++, with no audio samples and no third-party libraries.

This is [SanDiegoDude](https://github.com/SanDiegoDude/firing-order)'s fork of [Meenic/firing-order](https://github.com/Meenic/firing-order). The original engines and physics are Meenic's (MIT). The **parts-v6** build adds:

- a **parts menu** for exhaust, forced induction, boost, turbo size, blow-off valve, wastegate sound, tires, gearbox and gear ratios
- **drag-racing transmissions**: Powerglide, Lencodrive, Lenco 3/4/5, Bruno+Lenco, B&J and TH400
- **gearing presets**, from salt flats to drag race and hill climb
- **race timers** for 60 ft, 0–100 km/h (or 0–60 mph), 1/8 mile, 1/4 mile and 1 mile, plus **top speed** with the time and distance to reach it
- **session bests** and a **dyno** with horsepower and torque curves
- three **locomotive and generator diesels**: EMD 645, Cummins QSK95 and Cummins KTA19
- launch hold, ABS, a throttle curve and cabin bass
- real vehicle mass, drag, rolling resistance and gearing on most cars and bikes
- an Xbox-style controller with rumble on Windows

**Windows, no compiler:** download `firing-order-parts-v6-windows.zip` from [Releases](https://github.com/SanDiegoDude/firing-order/releases). The SHA-256 of `firing-order-parts-v6.exe` is `4da4cd5432f2a2a00690a8ec7ec64752319f816d10ecce35502456de0a413111`. That download has the first nineteen engines; build from source for the locomotive and generator diesels.

## Contents

- [Build](#build)
- [Drive](#drive)
- [Parts menu](#parts-menu)
- [Race timers, quarter miles and top speed](#race-timers-quarter-miles-and-top-speed)
- [Session bests and dyno](#session-bests-and-dyno)
- [The engines](#the-engines)
- [How it makes sound](#how-it-makes-sound)
- [Write sound files](#write-sound-files)
- [Add your own engine](#add-your-own-engine)
- [How it was made](#how-it-was-made)
- [Licence](#licence)

## Build

It is one source file. Keep optimisation on: an unoptimised build may be too slow for live sound.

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

Then run `./firing-order` (or `firing-order-parts-v6.exe` on Windows) from the program's folder. The terminal must be at least 80 x 24.

**On Linux and macOS**, use a terminal that reports key releases, such as kitty, Ghostty or foot. WezTerm can too, once you set [`config.enable_kitty_keyboard = true`](https://wezterm.org/config/lua/config/enable_kitty_keyboard.html). Other terminals work, but the pedals are less precise and you can't hold two at once, so there is no launch control. Windows always gets real key-up events.

Xbox-style controller support is **Windows only** (XInput, loaded at run time). The keyboard works whether or not a pad is connected.

## Drive

![The Supercharged V8 at 170 km/h, with the tachometer, g-meter, pedals and race timers](media/dashboard.png)

*The dashboard: the stock Supercharged V8 pulling hard in 4th gear, with the race timers running.*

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

**Launch control:** in first gear, hold the brake and the gas together (gas past about 3/4), then let go of the brake. Most cars and bikes have it. In automatic, you can also hold the e-brake at a stop and let go of it to launch.

**ABS** is on by default. Under hard braking it pulses the brakes so the wheels don't lock. There is no keyboard toggle; on Windows, D-pad up on a controller turns it off and on.

**The g-meter** fills to the right when the car speeds up and to the left when it brakes.

### Controller (Windows, Xbox-style)

The controller bindings appear on the dashboard when a pad is connected. Rumble follows the engine.

![The modified Hot Hatch Four at 155 mph after a quarter mile, with the controller bindings listed along the bottom](media/controller-quarter-mile.png)

*A controller run in mph: the modified Hot Hatch Four at 155 mph, with the 1/4 mile done in 11.12 s at 128 mph and the controller bindings shown along the bottom.*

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

## Parts menu

Press `M` (or Back on a controller) to open the parts menu, the toolkit for the current engine. Gas and brake pause while it is open.

- **Up/Down**, `W`/`S` or `K`/`J` pick a row.
- **Left/Right**, `A`/`D` or `[` `]` change it.
- `M`, Enter or Esc closes it. `N`/`P` still change engine while it is open.

Each engine keeps its own parts.

![The parts menu on the Turbo Straight-six, with glasspack exhaust, 1.9 bar of boost, drag slicks and a Lenco 4-speed](media/parts-menu.png)

*The parts menu on a modified Turbo Straight-six: glasspack exhaust, turbo at 1.9 bar, drag slicks and a stacked Lenco 4-speed.*

| Row | What it changes |
|---|---|
| **Exhaust** | The exhaust note. Choices: stock, default, stock silencers, street mufflers, turbo-back, glasspack / race can, straight pipe, open headers, two-stroke expansion chamber, aircraft stacks, short open pipe. |
| **Forced induction** | None, turbo or supercharger. |
| **Boost** | Boost pressure (needs a turbo or supercharger). |
| **Turbo size (spool)** | How quickly the turbo spools (turbo only). |
| **Blow-off valve** | The blow-off or flutter sound (turbo only). |
| **Wastegate sound** | Wastegate noise on or off (turbo only). |
| **Tires** | Drag slicks, street, race or off-road tires, which change grip. |
| **Gearbox** | The stock gearbox, a drag transmission, or 3–7, 10 or 16 speeds. |
| **Gear ratios** | Right/D opens the gear ratio editor. |
| **Reset this engine to stock parts** | Puts everything back to stock. |

### Drag transmissions

The Gearbox row lists the stock gearbox first, then the drag boxes, then 3–7, 10 and 16 speeds:

| Gearbox | Type |
|---|---|
| GM Powerglide | 2-speed automatic, torque converter |
| Lencodrive | 2-speed automatic, torque converter |
| Stacked Lenco 3 / 4 / 5-speed | Clutch, full-throttle shifts |
| Bruno converter drive + Lenco 4-speed | Converter drive with a Lenco |
| B&J 2-speed | Planetary, clutch |
| Billet TH400 3-speed | Lockup converter |
| TH400 custom 2-speed | Lockup converter |

![The Gearbox row of the parts menu showing the Stacked Lenco 4-speed](media/drag-gearboxes.png)

*Picking a drag transmission: the Gearbox row shows the Stacked Lenco 4-speed and its ratios.*

### Gear ratios

On **Gear ratios**, press Right/D to open the editor. It shows the overall engine-to-wheel ratio for each gear.

- **Gearing preset:** stock, salt flats (tall), highway, spirited driving, racing, drag race, hill climb / towing.
- **Final drive:** scales every gear.
- **Each gear:** ±2% per nudge.

Esc or Enter goes back to the parts menu; `M` closes it.

![The gear ratio editor with the Drag race preset selected](media/gear-ratios.png)

*The gear ratio editor with the Drag race preset: shorter gears for harder launches.*

## Race timers, quarter miles and top speed

The dashboard always shows the race timers: **60 ft**, **0–100 km/h** (0–60 mph when you switch units with `U`), **1/8 mile**, **1/4 mile** and **1 mile**. The 60 ft, 1/8 and 1/4 mile splits also show the speed at that point.

1. Stop the car and press `Y` (D-pad down on a controller) to arm the timers.
2. Launch. The timers start when the car moves.
3. Watch the splits fill in, with a ✓ once each one is reached.

![A quarter-mile run in the Supercharged V8 with 60 ft, 1/8 mile and 1/4 mile times](media/quarter-mile-timers.png)

*After a quarter mile: 60 ft in 1.80 s, the 1/8 mile in 6.81 s at 177 km/h, and the 1/4 mile in 10.40 s at 223 km/h.*

### Drag runs

There is no separate drag mode. To set up a drag car, open the parts menu and fit drag slicks, a drag transmission such as a Lenco or Powerglide, and the Drag race gearing preset, then run a quarter mile on the timers.

![The Supercharged V8 mid drag run with drag slicks and a Lenco 4-speed](media/drag-run.png)

*Mid drag run: the Supercharged V8 with drag slicks and a Lenco 4-speed, 60 ft done and the 1/8 mile coming up.*

### Top speed runs

The line under the timers shows the **max speed** of the current run, with the time and distance it took to reach it. Tall gearing helps: try the **Salt flats** preset in the gear ratio editor.

![A top speed run with the salt flats gearing, showing max speed with time and distance](media/top-speed-run.png)

*A top speed run in a modified Turbo Straight-six with salt flats gearing: 282.5 km/h, reached after 24.72 s and 1.31 km.*

## Session bests and dyno

**Session bests (`B`)** lists the best splits and top speed for the current vehicle. Each parts setup keeps its own bests, so you can compare a stock car with a modified one. Bests last for the current session only.

![Session bests for the Supercharged V8, comparing the stock setup with a modified one](media/session-bests.png)

*Session bests: the stock Supercharged V8 against the same car with drag slicks and a Lenco 4-speed.*

**Dyno (`D`)** runs the current engine and parts setup on a dyno and draws horsepower and torque against rpm, with the peak figures. The dyno takes a moment to run. Press `D` again to close it.

![The dyno for a modified Turbo Straight-six, with horsepower and torque curves](media/dyno.png)

*The dyno: 509 hp at 7,256 rpm and 612 Nm at 3,448 rpm from a modified Turbo Straight-six.*

## The engines

| | |
|---|---|
| **V engines** | Muscle V8, Supercharged V8, Flat-plane V8, Exotic V10, Grand Tourer V12, Grand Prix V10 |
| **Sixes, fives and fours** | Air-cooled Flat-six, Turbo Straight-six, Rally Five-cylinder, Hot Hatch Four, Boxer Four Turbo |
| **Bikes and oddballs** | Twin-rotor Rotary, Cruiser V-twin, Superbike Four, Two-stroke Dirt Bike, Fart Engine |
| **Heavy and airborne** | Semi-truck Diesel, Radial Aircraft, Fighter-plane V12 |
| **Locomotives and generators** | EMD 645 Diesel (20), Cummins QSK95 Diesel (21), Cummins KTA19 Diesel (22) |

Step through them with `←` `→` (from the first engine, `←` goes straight to the last). `--list` shows the numbers that `--render` takes.

The locomotive and generator diesels have a governor: the gas pedal sets an engine speed, and the governor finds the fuel to hold it, so the gas bar shows fuel rather than your foot. The EMD 645 is a two-stroke with exhaust valves in the head and air blown in through ports round the cylinder, so it fires 16 times a turn. Their pipe lengths, vehicles and gears are estimates, and so is the QSK95's firing order.

## How it makes sound

The program simulates each engine 96,000 times a second, and the sound comes out of that:

- Every cylinder has a volume, pressure, temperature and gas mass.
- Valves open by crank angle, and gas flows through them.
- Fuel burns and pushes the piston, which turns the crankshaft.
- Pressure waves run through the headers, mufflers and tailpipes and bounce off every joint.
- A clutch, gearbox, tires and car set the load on the engine.

So the V8 burble comes from its firing order, and the boxer rumble from headers of unequal length. The physics is simplified: it aims for believable sound, not engineering accuracy. On most cars and bikes, mass, drag, rolling resistance and gearing follow a real vehicle of that kind.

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
