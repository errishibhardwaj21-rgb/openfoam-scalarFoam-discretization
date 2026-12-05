import os
from paraview.simple import *

# Disable automatic camera reset on Show
paraview.simple._DisableFirstRenderCameraReset()

# Define the 6 cases: (folder_name, legend_label, RGB_color)
cases = [
    ("conv_upwind",       "upwind",       [0.50, 0.00, 0.50]),  # Purple
    ("conv_linearUpwind", "linearUpwind", [0.00, 0.65, 0.00]),  # Green
    ("conv_quadratic",    "quadratic",    [0.85, 0.10, 0.35]),  # Crimson
    ("conv_cubic",        "cubic",        [1.00, 0.70, 0.00]),  # Orange/Gold
    ("conv_vanLeer",      "vanLeer",      [0.00, 0.75, 0.90]),  # Cyan
    ("conv_QUICK",        "QUICK",        [0.10, 0.10, 0.85]),  # Blue
]

# Create a single Line Chart View
chartView = CreateView('XYChartView')
chartView.ViewSize = [1200, 750]
chartView.ChartTitle = 'Convection Schemes Comparison (t = 5 s)'
chartView.BottomAxisTitle = 'X Axis [m]'
chartView.LeftAxisTitle = 'T in K'
chartView.ShowLegend = 1
chartView.LegendLocation = 'TopRight'

# Set fixed axis ranges for clean comparison
chartView.LeftAxisUseCustomRange = 1
chartView.LeftAxisRangeMinimum = -0.2
chartView.LeftAxisRangeMaximum = 1.2
chartView.BottomAxisUseCustomRange = 1
chartView.BottomAxisRangeMinimum = -5.0
chartView.BottomAxisRangeMaximum = 5.0

plot_filters = []
timesteps = []

for folder, label, color in cases:
    foam_file = os.path.join(folder, f"{label}.foam")
    if not os.path.exists(foam_file):
        open(foam_file, "w").close()

    # Load OpenFOAM case
    reader = OpenFOAMReader(registrationName=label, FileName=foam_file)
    reader.MeshRegions = ['internalMesh']
    reader.CellArrays = ['T']
    reader.UpdatePipeline()

    if not timesteps and len(reader.TimestepValues) > 0:
        timesteps = list(reader.TimestepValues)

    # Apply Plot Over Line from (-5, 0, 0) to (5, 0, 0)
    pol = PlotOverLine(registrationName=f"POL_{label}", Input=reader)
    pol.Point1 = [-5.0, 0.0, 0.0]
    pol.Point2 = [5.0, 0.0, 0.0]
    pol.Resolution = 1000
    pol.UpdatePipeline()

    # Display in the Line Chart View
    disp = Show(pol, chartView, 'XYChartRepresentation')
    disp.UseIndexForXAxis = 0
    disp.XArrayName = 'Points_X'

    # Show ONLY 'T' and rename its legend entry to the scheme name
    disp.SeriesVisibility = ['T']
    disp.SeriesLabel = ['T', label]
    disp.SeriesColor = ['T', str(color[0]), str(color[1]), str(color[2])]
    disp.SeriesLineThickness = ['T', '2']
    disp.SeriesLineStyle = ['T', '1']  # Solid line

    plot_filters.append((pol, disp, label, color))

# Re-apply clean legend names & colors after all series are registered
for pol, disp, label, color in plot_filters:
    disp.SeriesVisibility = ['T']
    disp.SeriesLabel = ['T', label]
    disp.SeriesColor = ['T', str(color[0]), str(color[1]), str(color[2])]
    disp.SeriesLineThickness = ['T', '2']

# 1. Save screenshot at t = 0
if timesteps:
    chartView.ViewTime = timesteps[0]
    chartView.ChartTitle = f'Convection Schemes Comparison (t = {timesteps[0]:.1f} s)'
    Render(chartView)
    SaveScreenshot('convection_t0.png', chartView, ImageResolution=[1600, 1000])
    print("Saved: convection_t0.png")

    # 2. Save screenshot at final time (t = 5 s)
    chartView.ViewTime = timesteps[-1]
    chartView.ChartTitle = f'Convection Schemes Comparison (t = {timesteps[-1]:.1f} s)'
    Render(chartView)
    SaveScreenshot('convection_t5.png', chartView, ImageResolution=[1600, 1000])
    print("Saved: convection_t5.png")
