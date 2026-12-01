# Simulator GUI

This page describes the graphical user interface of the SPHSimulator. Besides controlling the simulation and changing parameters, the GUI provides several tools to analyze a simulation, e.g. to inspect single particles, to plot values over time, to monitor the solver or to stop the simulation automatically when something goes wrong.

![SPHSimulator GUI: settings window (left), 3D view with color bar (right) and log window (bottom). The selected particles are rendered in red.](images/gui_overview.jpg)

## Overview

The GUI consists of the 3D view and the following windows, which can be docked at the borders of the main window or moved freely:

* **Settings:** simulation time, pause/stop settings and all parameters of the simulation, sorted in tabs.
* **Log:** log messages of the simulator.
* **Particle info:** current values of the selected particles and a plot of particle values over time (see [Particle info window](#particle-info-window)).
* **Simulation statistics:** time series of global quantities like the time step size or the density error and a histogram of the color field (see [Simulation statistics window](#simulation-statistics-window)).

The particle info window and the statistics window are opened in the menu **GUI**. 

The GUI settings (scaling, window positions and sizes, opened windows, camera mode, etc.) are stored in the file `imgui.ini` in the working directory and restored at the next start.

## Menu

* **File**
	* *Write scene file* (Ctrl+W): write the current scene including all parameters to a scene file.
	* *Save state* (Ctrl+S): save the complete state of the simulation.
	* *Load state* (Ctrl+L): load a simulation state (only available if the simulator was built with file dialog support).
* **Simulation**
	* *Pause/run simulation* (Space)
	* *Reset simulation* (R)
	* *Single step* (+ on the numeric keypad): perform a single time step.
	* *Print particle info* (I): print all field values of the selected particles to the log.
	* *Rescale scalar field* (M): recompute the min. and max. value for the color-coding of the color field.
* **GUI**
	* *V-Sync*: turn vertical synchronization on/off (requires a restart).
	* *Alternative camera controls*: Blender-style camera controls (see [Camera control](#camera-control)).
	* *Scale*: scale the GUI (100% - 200%), e.g. for high resolution displays.
	* *Show log window*, *Show particle info window*, *Show statistics window*: open/close the corresponding window.

## Camera control

**Standard camera controls**

* Alt + left mouse button: rotate
* Shift + left mouse button: move
* Ctrl + left mouse button: zoom (move forward/backward)
* A / Y: move forward/backward
* Arrow keys: move the camera
* Mouse wheel: change the speed of the movement with the keys

**Alternative camera controls** (menu GUI)

* Middle mouse button: rotate
* Shift + middle mouse button: move
* Ctrl + middle mouse button or mouse wheel: zoom

**Rotation center**

By default the camera rotates around the origin. When analyzing a part of the scene it is more convenient to rotate around the selected particles. The following functions are available in the tab *Visualization* in the section *Camera* of the settings window:

* *Focus on selection* (F): the camera moves smoothly to the selected particles, so that they are in the center of the view, and rotates around them.
* *Reset center* (Shift+F): the camera rotates around the origin again.
* *Follow selection*: the camera follows the selected particles during the simulation, e.g. to observe a moving particle.

The initial camera position can be defined in the scene file or in the tab *Visualization* (*Camera position*, *Camera lookat*).

## Selecting particles

Particles are selected with the left mouse button (without a modifier key):

* **Click:** selects the particle under the mouse cursor which is nearest to the camera.
* **Drag a rectangle:** selects all particles inside the rectangle.
* **Select max./min.:** the buttons in the tab *Fluid Model* (next to *Rescale*) select the particle with the maximum/minimum value of the current color field, e.g. the particle with the highest velocity or pressure. Afterwards press F to move the camera to this particle.

The selected particles are rendered in red. Particles which are hidden by the clipping plane cannot be selected. The selection is tracked by the particle IDs, i.e., it stays valid when the particles are sorted (z-sort). When the simulation is reset, the selection is kept for all particles which still exist after the reset (e.g. emitted particles are removed from the selection).

The selected particles can be dragged with the middle mouse button, which adds a velocity in the direction of the mouse movement.

The selection is used by many of the analysis tools described below: particle info window, plots, neighbors, trajectories, arrows, the camera focus and the clipping plane.

## Settings window

At the top of the settings window the most important general settings are always visible: the current simulation time, the time step size, *Pause*, *Pause simulation at* and *Stop simulation at*.

The remaining parameters are sorted in tabs. Each tab is divided into sections. All parameters show a tooltip with a description and the corresponding key in the scene file when the mouse hovers over them.

* **Simulation:** parameters of the simulation (2D simulation, z-sort, particle radius, gravitation, simulation method, boundary handling method), the CFL condition, the SPH kernels and the parameters of the pressure solver. Read-only values like the number of solver iterations of the last step are also shown here.
* **Fluid Model:** the parameters of the fluid model which is chosen in *Current fluid model*:
	* *Color field*: the particle field which is used for the color-coding (for vector and matrix fields the norm is used).
	* *Color map*: None, Jet, Plasma, CoolWarm, BlueWhiteRed or Seismic.
	* *Min. value (shader)*, *Max. value (shader)*: value range of the color map.
	* *Rescale*: determine the range automatically from the current values (key M). *Select max.*/*Select min.*: select the particle with the maximum/minimum value (see [Selecting particles](#selecting-particles)).
	* *Visible*: show/hide the fluid phase.
	* The parameters of the fluid model and its non-pressure forces (viscosity, vorticity, surface tension, drag, elasticity, XSPH).
* **Visualization:** wireframe mode, color bar, number of time steps per render update, rendering of boundaries/walls, camera, clipping plane, neighbors, trajectories and arrows (see [Visualization tools](#visualization-tools)).
* **Export:** settings of the data export, e.g. the export rate (FPS), the exported particle attributes, the export of the simulation state and the activation of the particle and rigid body exporters.
* **Debug Tools:** stop conditions (see [Stop conditions](#stop-conditions)) and, if the simulator is built with debug tools, additional debug fields.
* **Scripts:** settings of the embedded Python script (only if the simulator is built with embedded Python support, see [Embedded Python](py_embedded_python.md)).

## Visualization tools

The following tools can be found in the tab *Visualization* of the settings window.

### Color bar

The color bar in the lower right corner of the 3D view shows the current color map, the name of the color field and the value range (min., center and max. value). If there are several fluid phases, a color bar is shown for each visible phase. The color bar can be turned off with the option *Color bar* in the section *General*.

<img src="https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/doc/images/gui_color_bar.jpg" width="271" alt="Color bars of two fluid phases with different color fields and color maps.">


### Clipping plane

The clipping plane hides all particles on one side of an axis-aligned plane, so that the inside of the fluid becomes visible.

* *Enable*: turn the clipping on/off.
* *Normal*: the axis which is perpendicular to the plane (X, Y or Z).
* *Position*: position of the plane along the axis (drag the slider or Ctrl+click to enter a value).
* *Flip side*: show the particles below instead of above the plane.
* *Show plane*: draw the outline of the plane.
* *Slab*: only a layer (slab) of the given *Thickness* above the plane is visible. This is useful to look at a thin slice through the fluid.
* *Move to selection*: moves the plane to the selected particles, so that they lie on the cut surface. The side of the plane which faces the camera is hidden, so the selected particles are visible. In slab mode the thickness is increased if required, so that all selected particles are inside the slab.
* *Fit to scene*: recompute the range of the slider from the current scene extent.

Hidden particles cannot be selected, and the arrows as well as the histogram (option *Visible only*) ignore them.

![Clipping plane in slab mode: only the particles between the two planes (yellow outlines) are visible. The settings are in the tab Visualization (left).](images/gui_clipping_plane.jpg)

### Neighbors

If *Show neighbors* is enabled, all particles within the support radius of the selected particles are highlighted: fluid particles in orange and boundary particles in green (boundary particles only exist for the boundary handling method of Akinci et al. 2012). Additionally, the particle info window shows the number of fluid and boundary neighbors and the distance to the nearest neighbor for each selected particle. This helps to analyze, for example, particle deficiency at the free surface or at boundaries and particle clustering. 

The neighbors are determined from the current particle positions for the first 10 selected particles.

![Neighbors of a selected particle (red) at a wall: fluid neighbors in orange, boundary neighbors in green.](images/gui_neighbors.jpg)

### Trajectories

If *Show trajectories* is enabled, the trajectories of the selected particles are recorded during the simulation and drawn as lines (one color per particle, at most 50 particles). The recording starts when a particle is selected. 

* *Max. points*: maximal number of points per trajectory, older points are removed.
* *Clear*: removes the recorded points.

Note that the trajectories can be hidden by other particles. Use the clipping plane to look inside the fluid.

![Trajectories of the selected particles (red) in a dam break simulation.](images/gui_trajectories.jpg)

### Arrows

Arrows can be drawn for a vector field, e.g. the velocity or the vorticity.

* *Field*: the vector field.
* *Particles*: arrows for the selected particles or for all particles. For all particles *Every n-th* defines that only an arrow for every n-th particle is drawn.
* *Same length*: all arrows have the same length, i.e., only the direction is shown.
* *Scale*: the length of an arrow is scale times the norm of the vector. *Auto* determines the scale such that the longest arrow has a length of five particle diameters.

![Velocity arrows of the selected particles (red) in a dam break simulation.](images/gui_arrows.jpg)

## Particle info window

The particle info window (menu *GUI*) shows information about the selected particles and is updated in each simulation step. It consists of three parts:

* **Time and selection:** the current simulation time and the number of selected particles.
* **Plot:** a plot of a particle value over time (see below).
* **Particle values:** the values of all fields of the selected particles (at most 50 particles). Vectors are shown with their components and their norm, matrices are shown as matrix. If *Show neighbors* is enabled (see [Neighbors](#neighbors)), the number of neighbors and the distance to the nearest neighbor are shown as well.

<img src="https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/doc/images/gui_particle_info.jpg" width="420" alt="Particle info window: simulation time and selection (top), plot of the velocity norm of the selected particle over time (middle) and the values of all fields of the particle including the number of neighbors (bottom).">


### Plot

The plot shows a field value of a selected particle over the simulation time. Choose the particle, the field and, for vector fields, the component (x, y, z or norm). Other non-scalar fields are plotted as norm. The values are recorded in each simulation step while the window is open.

* Mouse wheel: zoom, drag: move, double click: fit the plot to the data. 
* *Auto-fit*: the axes are adapted to the data in each frame. Turn it off to zoom and move freely.
* *Pin*: keeps the current curve in the plot and continues recording it, also if the particle is not selected anymore. Then choose another particle or field to compare several curves in one plot. The pinned curves are listed below the plot and can be removed with the button "x".
* *Clear plot*: removes the recorded data of all curves.
* *Export CSV*: writes the curves to a CSV file (see [CSV export](#csv-export)).

<img src="https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/doc/images/gui_particle_plot.jpg" width="619" alt="Particle plot with three pinned curves: the velocity norm of two particles and the norm of the position of a third particle.">


## Simulation statistics window

The statistics window (menu *GUI*) monitors the simulation by recording global quantities in each simulation step:

* the time step size and the CFL number (time step size times max. velocity divided by the particle diameter),
* the outputs of the solvers, e.g. the number of iterations of the pressure solver, the divergence solver or an implicit viscosity solver,
* for each fluid phase: the average and the maximal density error, the maximal velocity and the number of particles.

The density error is the compression (rho - rho0)/rho0 of the densities computed by the solver in the last step (only compression counts as error, as in the pressure solvers). 

The table shows the current, minimal and maximal value of each quantity. Use the checkbox in the first column to plot a quantity. All plots share the same time axis.

The statistics are recorded while the window is open. If *Record in background* is enabled, they are also recorded while the window is closed, so that the history is available when a problem is noticed. This costs some time in each simulation step.

* *Auto-fit*, *Clear*: as for the particle plot.
* *Export CSV*: writes all recorded quantities (not only the plotted ones) to a CSV file (see [CSV export](#csv-export)).

<img src="https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/doc/images/gui_statistics.jpg" width="371" alt="Simulation statistics window: table with the current, min. and max. values of all recorded quantities (top) and plots of the time step size, the iterations of the pressure and the divergence solver of DFSPH and the average density error (bottom).">


### Histogram of the color field

The histogram at the bottom of the statistics window shows the distribution of the color field values (the same values as used for the color-coding, i.e., the norm for vector fields). It is turned off by default and can be enabled with the checkbox *Enable*.

* *Fluid model*: the fluid phase (only if there are several phases).
* *Bins*: number of bins.
* *Color map range*: use the value range of the color map instead of the min./max. value of the data. Values outside of the range are counted separately. This shows how many particles are clamped in the color-coding.
* *Log. scale*: logarithmic scale for the number of particles, e.g. to see a few outliers.
* *Selected particles only*: only consider the selected particles.
* *Visible only*: ignore the particles which are hidden by the clipping plane.

Additionally, the number of values, the mean value, the standard deviation and the min./max. value are shown.

<img src="https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/doc/images/gui_histogram.jpg" width="368" alt="Histogram of the velocity norm of all particles with 50 bins.">


## Stop conditions

The stop conditions in the tab *Debug Tools* pause the simulation automatically if a problem occurs:

* *NaN/Inf values*: a particle has an invalid position, velocity or density (enabled by default).
* *Velocity >*: the velocity of a particle exceeds the given value.
* *Density error >*: the compression of a particle exceeds the given value (in percent).

If a condition is triggered, the simulation is paused immediately (the remaining steps of the current render update are skipped), the particle which caused the stop is selected and a message with the time, the particle ID and the index is written to the log. Optionally, the camera focuses on the particle (*Focus camera*) and the particle info window is opened (*Open particle info*). The triggered condition is disabled afterwards, so that the simulation can be continued. Enable it again to continue the monitoring.

## CSV export

The particle plot and the statistics can be exported as CSV file. If the simulator was built with file dialog support, a dialog opens in the output directory, otherwise the file is written directly to the output directory. The path of the file is printed in the log.

The files use a semicolon as separator and a point as decimal separator. Comment lines start with `#`. The files can be loaded, for example, with pandas:

```python
import pandas as pd
data = pd.read_csv("statistics.csv", sep=";", comment="#")
```

For a single curve of the particle plot, the file contains the columns time and value. For several curves, each curve has its own time and value column, since the curves can be recorded in different time intervals.

## Example: finding the cause of an instability

1. Open the statistics window and enable the stop conditions *NaN/Inf values* and *Velocity >* with a suitable threshold.
2. Run the simulation. If a condition is triggered, the simulation is paused, the particle is selected and the camera moves to it.
3. Look at the plots in the statistics window: did the time step size drop, did the number of solver iterations reach the maximum or did the density error increase?
4. Enable *Show neighbors* to check the neighborhood of the particle and use the clipping plane (*Move to selection*, *Slab*) to look at the particle inside the fluid.
5. Look at the values of the particle in the particle info window. Reset the simulation (the selection is kept), enable the trajectories and plot the relevant fields of the particle while the simulation runs again.
