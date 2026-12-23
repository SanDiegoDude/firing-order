# Firing Order

Nineteen engines you can drive from your terminal. Every sound is simulated live in C++, with no audio samples and no third-party libraries.

![The dashboard with the Exotic V10 at 8,400 rpm](media/screenshot.png)

**[Watch the demo with sound](media/demo.mp4)** (68 seconds)

## How it makes sound

The program simulates each engine 96,000 times a second, and the sound comes out of that:

- Every cylinder has a volume, pressure, temperature and gas mass.
- Valves open by crank angle, and gas flows through them.
- Fuel burns and pushes the piston, which turns the crankshaft.
- Pressure waves run through the headers, mufflers and tailpipes and bounce off every joint.
- A clutch, gearbox, tyres and car set the load on the engine.

So the V8 burble comes from its firing order, and the boxer rumble from headers of unequal length. The physics is simplified: it aims for believable sound, not engineering accuracy.

## The engines

| | |
|---|---|
| **V engines** | Muscle V8, Supercharged V8, Flat-plane V8, Exotic V10, Grand Tourer V12, Grand Prix V10 |
| **Sixes, fives and fours** | Air-cooled Flat-six, Turbo Straight-six, Rally Five-cylinder, Hot Hatch Four, Boxer Four Turbo |
| **Bikes and oddballs** | Twin-rotor Rotary, Cruiser V-twin, Superbike Four, Two-stroke Dirt Bike, Fart Engine |
| **Heavy and airborne** | Semi-truck Diesel, Radial Aircraft, Fighter-plane V12 |

## Build

It is one source file. With CMake, on any system:

```sh
cmake -S . -B build
cmake --build build --config Release
```

Or directly:

```sh
# Linux
g++ -O2 -std=c++17 firing-order.cpp -o firing-order -pthread -ldl
# macOS
clang++ -O2 -std=c++17 firing-order.cpp -o firing-order -framework AudioToolbox
# Windows (Visual Studio developer prompt)
cl /O2 /std:c++17 /EHsc /utf-8 firing-order.cpp
```

CMake puts the program in `build/`, or in `build\Release\` with Visual Studio. The direct commands put it in the current folder.

Keep optimisation on. An unoptimised build may be too slow for live sound.

## Drive

In the program's folder, run `./firing-order` (just `firing-order` in the Windows Command Prompt). The terminal must be at least 80 x 24.

| Key | Action | Key | Action |
|---|---|---|---|
| `W` / `↑` | Gas | `←` `→` | Change engine |
| `S` / `↓` | Brake | `G` | Automatic gearbox |
| `X` / `Z` | Gear up / down | `T` | Traction control |
| `V` | Clutch | `C` | Microphone: outside, engine bay, cabin |
| `Space` | Blip the throttle | `A` | Let it drive itself |
| `0`-`9` | Hold a throttle position | `R` | Record to a WAV file |
| `E` | Ignition | `+` `-` / `Q` | Volume / quit |

**Launch control:** in first gear, hold the brake and the gas together, then let go of the brake. Most of the cars and bikes have it.

**The g-meter** fills to the right when the car speeds up and to the left when it brakes.

**On Linux and macOS**, use a terminal that reports key releases, such as kitty, Ghostty or foot. WezTerm can too, once you set [`config.enable_kitty_keyboard = true`](https://wezterm.org/config/lua/config/enable_kitty_keyboard.html). Others work, but the pedals are less precise and you can't hold two at once, so there is no launch control.

**On Windows**, an Xbox-style controller works as well. The keyboard is unchanged. Quit and record stay on `Q` and `R`. When a controller is connected, the dashboard shows the controller controls; if it disconnects, the keyboard list comes back.

| Control | Action | Control | Action |
|---|---|---|---|
| Right trigger | Gas (analog) | Left trigger | Brake (analog) |
| X | Clutch | A | Blip the throttle |
| D-pad up / down | Gear up / down | Y | Ignition |
| Right bumper | Automatic gearbox | B | Traction control |
| D-pad left/right, or left stick | Change engine | Left bumper | Microphone: outside, engine bay, cabin |
| Right stick up / down | Volume | Back | Let it drive itself |
| Start | Rumble on / off | Keyboard `Q` / `R` | Quit / record |

Left stick click still toggles traction control, and right stick click still changes the microphone.

**Rumble** follows the engine: idle lope, load, limiter and gear shifts. Start turns it on or off. XInput is loaded at run time, so the program still starts if Windows has no controller support.

## Write sound files

```sh
./firing-order --list                       # numbered list of engines
./firing-order --render 6 v10.wav 30        # 30 seconds of engine 6
./firing-order --render-all sounds 30       # every engine
./firing-order --test                       # check every engine on this computer
```

## Add your own engine

Copy an entry in `makeEngines()` in `firing-order.cpp` and change the numbers: firing order, displacement, pipe lengths, redline and so on. Loudness sets itself.

## How it was made

Claude Opus 5.6 wrote and tested the code from my prompts and feedback. It can't hear, so it tuned the sound by measuring it: harmonics, idle speed, rev times and noise.

## Licence

[MIT](LICENSE)
