# Flight-Dynamics-Autopilot

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25680043.svg)](https://doi.org/10.5281/zenodo.25680043)

How far can the centre of gravity move on a light aircraft before it stops flying well, and does one autopilot still work across that whole range?

I started this as a course project on CG effects during my M.Tech and rebuilt it with published data. The aircraft is the Navion, the four-seat light airplane used in Nelson's textbook, with stability derivatives from the NASA data report by Teper (1969).

Plain MATLAB only, no toolboxes.

## What it does

1. Builds the linear longitudinal and lateral models and finds the five modes. They match the NASA report to within 0.05 %.
2. Checks the handling qualities against MIL-F-8785C (Class I, cruise, Level 1), including the CAP.
3. Designs an LQR altitude hold (elevator, with integral action) and a yaw damper with a washout.
4. Moves the CG along the chord and repeats the checks, flying the same autopilot gains each time.
5. Flies the same autopilot on a nonlinear 6-DOF model to see how big a climb the linear design can handle.

## Results

| | |
|---|---|
| Neutral point | 0.449 of the chord (nominal CG 0.295) |
| Short period Level 1 (damping and CAP) | whole range up to the neutral point |
| Aft limit with a 5 % static margin | 0.40 of the chord |
| Altitude hold, 30 m climb | no overshoot, settles in about 17 s at every CG from 0.15 to 0.45 |
| 5 m/s downdraft | altitude loss 10.6 m without the autopilot, 2.2 m with it |
| Yaw damper | Dutch roll damping 0.20 to 0.56 |

![CG study](images/cg_study.png)

Moving the CG aft lowers the short-period frequency and the CAP. The two roots turn real at about 0.42 and one goes unstable past the neutral point. The autopilot hides this: it still holds altitude a little behind the neutral point, so the pilot would not notice the aircraft has become unstable. That is a reason to keep the CG limit, not to relax it.

I could not get the certified CG limits (FAA TCDS) or the elevator power and trim data, so the forward limit is not covered here.

## Linear design on the nonlinear aircraft

The 6-DOF model uses the full rigid-body equations with the same NASA data. Linearised at trim it gives the same modes as the linear models (within 0.5 %, the slow spiral within 2 %).

![6-DOF](images/sixdof.png)

Up to about 100 m the climb matches the linear model. Beyond that it does not. Thrust is fixed, so the elevator can only trade speed for height. In a 150 m climb the speed falls from 54 to 20 m/s and the angle of attack rises by almost 30°, which is past where linear aerodynamics can be trusted (a real Navion would stall). At 200 m the aircraft never settles. The linear model can't show this, because in it every climb looks the same, just scaled. A bigger altitude change needs the throttle in the loop.

The aerodynamics in the 6-DOF stay linear, so it says nothing reliable about stall itself.

![Modes](images/modes.png)
![Altitude hold](images/altitude_hold.png)
![Yaw damper](images/yaw_damper.png)

## Run

```matlab
main
runtests('tests')
```

## References

- G. L. Teper, *Aircraft Stability and Control Data*, NASA CR-96008, 1969.
- R. C. Nelson, *Flight Stability and Automatic Control*, 2nd ed., McGraw-Hill, 1998.
- MIL-F-8785C, *Flying Qualities of Piloted Airplanes*, 1980.
- H. Bihrle, *A Handling Qualities Theory for Precise Flight Path Control*, AFFDL-TR-65-198, 1966.
- D. McRuer, I. Ashkenas, D. Graham, *Aircraft Dynamics and Automatic Control*, Princeton, 1973.

## License

MIT. Made by Abdilatif Mohamednor Mohamed.
