# ArmTrace

How long does it take a simulated Stanford arm to push against a wall with 20 newtons of force and stay there

![Contact force over three seconds](Contact.png)

I started at the end of the run and worked backward until I found the last sample outside the target band

At 665 milliseconds on the simulation clock the force was within two percent of the target and stayed there for the rest of the three second run

## Same gains different result

![Joint three error with and without gravity compensation](Gravity.png)

The third joint slides so I plotted its error in millimeters

With plain PD control the joint was still about 2195 millimeters off target after 20 seconds

With gravity compensation the final error dropped below one micrometer in this model

Both runs started from the same pose with the same controller gains

## Try it with the saved data

Run these commands from the repo root to rebuild both plots and check the analysis

```sh
python -m pip install -r requirements.txt
python armtrace.py
python -m unittest
```

## Run the simulations

I ran the supplied MATLAB scripts and Simulink models in R2026b and built the Python analysis around the exported data

The plots use the standalone MATLAB runs

Start a fresh MATLAB session in the repo root since the scripts clear the workspace and close open figures

```matlab
ch3p_RUN_ME_ONCE
```

For the full model suite use Simulink with Symbolic Math Toolbox and Control System Toolbox

```matlab
check_python_reference
Code_Paul
run_general_model
```

The standalone results go into `ch3p_output` and the model results go into `Paul_output`

The scripts save MATLAB figures by default

To export PNG files from MATLAB as well run this before starting the simulations

```matlab
setenv('ARMTRACE_PNG','1')
```

To plot a fresh run copy these three files from `ch3p_output` into the repo root and rerun the Python script

```text
force_control_Bc320.csv
run_1.csv
run_2.csv
```

## Credits

The original models and scripts came with the project and are shared with permission

My work covered running the simulations and checking the results and building the plots and tests here
