/*
 * A mathplot example: The Lotka-Volterra (Volterra-Lotka) RD system. Symbol names
 * match those given in the text 'Nonlinear parabolic and elliptic equations', Pau, 1992
 * (Plenum Press).
 *
 * Author: Seb James
 * Date: February 2021
 */

#define FLT float

/*!
 * General STL includes used here
 */
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <list>
#include <string>
#include <sstream>
#include <limits>
#include <chrono>

import sm.config;
import sm.vec;
import mplot.visual;
import mplot.hexgridvisual;
import mplot.colourmap;
import mplot.tools;

// The Lotka Volterra reaction diffusion class
import rd_lv;

//! Helper function to save PNG images with a suitable name
void savePngs (const std::string& logpath, const std::string& name,
               std::uint32_t frameN, mplot::Visual<>& v)
{
    std::stringstream ff1;
    ff1 << logpath << "/" << name<< "_";
    ff1 << std::setw(5) << std::setfill('0') << frameN;
    ff1 << ".png";
    v.saveImage (ff1.str());
}

/*!
 * main(): Run a simulation, using parameters obtained from a JSON file.
 *
 * The path to this JSON file is the only argument required for the program. An
 * example JSON file is provided with this example (see schnak.json).
 */
int main (int argc, char **argv)
{
    using std::chrono::milliseconds;
    using std::chrono::duration_cast;
    using std::chrono::steady_clock;

    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " /path/to/params.json\n";
        return 1;
    }
    std::string paramsfile (argv[1]);

    /*
     * Set up sm::Config (JSON reader/writer) for reading the parameters
     */
    sm::config conf(paramsfile);
    if (!conf.ready) {
        std::cerr << "Error setting up JSON config: " << conf.emsg << std::endl;
        return 1;
    }

    /*
     * Get simulation-wide parameters from JSON
     */
    const std::uint32_t steps = conf.get<std::uint32_t> ("steps", 1000UL);
    if (steps == 0) {
        std::cerr << "Not much point simulating 0 steps! Exiting.\n";
        return 1;
    }
    // After how many simulation steps should a log of the simulation data be written?
    const std::uint32_t logevery = conf.get<std::uint32_t> ("logevery", 100UL);
    // If true, write over an existing set of logs
    bool overwrite_logs = conf.get<bool> ("overwrite_logs", false);

    // Handling of log path requires a few lines of code:
    std::string logpath = conf.get<std::string> ("logpath", "fromfilename");
    std::string logbase = "";
    if (logpath == "fromfilename") {
        // Using json filename as logpath
        std::string justfile = paramsfile;
        // Remove trailing .json and leading directories
        std::vector<std::string> pth = mplot::tools::stringToVector (justfile, "/");
        justfile = pth.back();
        mplot::tools::searchReplace (".json", "", justfile);
        // Use logbase as the subdirectory into which this should go
        logbase = conf.get<std::string> ("logbase", "logs/");
        if (logbase.back() != '/') { logbase += '/'; }
        logpath = logbase + justfile;
    }
    if (argc == 3) {
        std::string argpath(argv[2]);
        std::cerr << "Overriding the config-given logpath " << logpath
                  << " with " << argpath << std::endl;
        logpath = argpath;
        if (overwrite_logs == true) {
            std::cerr << "WARNING: You set a command line log path.\n"
                      << "       : Note that the parameters config permits the program to OVERWRITE LOG\n"
                      << "       : FILES on each run (\"overwrite_logs\" is set to true).\n";
        }
    }

    // The length of one timestep
    const FLT dt = static_cast<FLT>(conf.get<double> ("dt", 0.00001));

    std::cout << "steps to simulate: " << steps << std::endl;

    // Parameters from the config that apply only to plotting:
    const std::uint32_t plotevery = conf.get<std::uint32_t> ("plotevery", 10);
    // Should the plots be saved as png images?
    const bool saveplots = conf.get<bool> ("saveplots", false);
    // If true, then write out the logs in consecutive order numbers,
    // rather than numbers that relate to the simulation timestep.
    const bool vidframes = conf.get<bool> ("vidframes", false);
    std::uint32_t framecount = 0;

    // Window width and height
    const std::uint32_t win_width = conf.get<std::uint32_t> ("win_width", 1025UL);
    std::uint32_t win_height_default = static_cast<std::uint32_t>(0.8824f * (float)win_width);
    const std::uint32_t win_height = conf.get<std::uint32_t> ("win_height", win_height_default);

    // Set up the mplot::Visual object which provides the visualization scene (and
    // a GLFW window to show it in)
    mplot::Visual<> v1 (win_width, win_height, "Lotka Volterra RD");
    // Set a dark blue background (black is the default). This value has the order
    // 'RGBA', though the A(alpha) makes no difference.
    v1.bgcolour = {0.0f, 0.0f, 0.2f, 1.0f};
    // You can tweak the near and far clipping planes
    v1.zNear = 0.001;
    v1.zFar = 20;
    // And the field of view of the visual scene.
    v1.fov = 45;
    // You can lock movement of the scene
    v1.sceneLocked (conf.get<bool> ("sceneLocked", false));
    // You can set the default scene x/y/z offsets
    v1.setSceneTrans (conf.get<float> ("x_default", 0.0f),
                      conf.get<float> ("y_default", 0.0f),
                      conf.get<float> ("z_default", -5.0f));
    // Make this larger to "scroll in and out of the image" faster
    v1.scenetrans_stepsize = 0.5;

    // if using plotting, then set up the render clock
    steady_clock::time_point lastrender = steady_clock::now();

    /*
     * Instantiate and set up the model object
     */
    sm::rd_lv<FLT> RD;

    RD.svgpath = ""; // We'll do an elliptical boundary, so set svgpath empty
    RD.ellipse_a = conf.get<FLT> ("ellipse_a", FLT{0.8});
    RD.ellipse_b = conf.get<FLT> ("ellipse_b", FLT{0.6});
    RD.logpath = logpath;

    // Control the size of the hexes, and therefore the number of hexes in the grid
    RD.hextohex_d = conf.get<float> ("hextohex_d", 0.01f);

    // Boundary fall-off distance, this is used to ensure that initial noise in the
    // system rolls off to zero at the boundary.
    RD.boundaryFalloffDist = conf.get<float> ("boundaryFalloffDist", 0.01f);

    // After setting the first few features, we can call the allocate function to set
    // up all the vectors in the RD object:
    RD.allocate();

    // After allocate(), we can set up parameters:
    RD.set_dt(dt);

    // Set the model parameters:
    RD.a1 = conf.get<FLT> ("a1", FLT{1});
    RD.b1 = conf.get<FLT> ("b1", FLT{1});
    RD.c1 = conf.get<FLT> ("c1", FLT{1});
    RD.a2 = conf.get<FLT> ("a2", FLT{1});
    RD.b2 = conf.get<FLT> ("b2", FLT{1});
    RD.c2 = conf.get<FLT> ("c2", FLT{1});
    RD.D1 = conf.get<FLT> ("D1", FLT{0.1});
    RD.D2 = conf.get<FLT> ("D2", FLT{0.1});

    // Now parameters are set, call init(), which in this example simply initializes A
    // and B with noise.
    RD.init();

    /*
     * Now create a log directory if necessary, and exit on any
     * failures.
     */
    if (mplot::tools::dirExists (logpath) == false) {
        mplot::tools::createDir (logpath);
        if (mplot::tools::dirExists (logpath) == false) {
            std::cerr << "Failed to create the logpath directory "
                      << logpath << " which does not exist.\n";
            return 1;
        }
    } else {
        // Directory DOES exist. See if it contains a previous run and
        // exit without overwriting to avoid confusion.
        if (overwrite_logs == false
            && (mplot::tools::fileExists (logpath + "/params.json") == true
                || mplot::tools::fileExists (logpath + "/positions.h5") == true)) {
            std::cerr << "Seems like a previous simulation was logged in " << logpath << ".\n"
                      << "Please clean it out manually, choose another directory or set\n"
                      << "overwrite_logs to true in your parameters config JSON file.\n";
            return 1;
        }
    }

    // As RD.allocate() as been called (and log directory has been created/verified
    // ready), positions can be saved to an HDF5 file:
    RD.savePositions();

    // Before starting the simulation, create the HexGridVisuals.

    // Spatial offset, for positioning of HexGridVisuals
    sm::vec<float> spatOff = {0.0f, 0.0f, 0.0f};
    float xzero = 0.0f;

    // A. Offset in x direction to the left.
    xzero -= 0.5*RD.hg->width();
    spatOff = { xzero, 0.0, 0.0 };
    auto uvm = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
    uvm->set_parent (v1.get_id());
    uvm->setScalarData (&(RD.u));
    uvm->zScale.set_params (0.2f, 0.0f);
    uvm->addLabel ("Population u", { -0.2f, RD.ellipse_b*-1.4f, 0.01f }, mplot::TextFeatures(0.1f, 48, mplot::colour::white));
    uvm->finalize();
    auto uvmp = v1.addVisualModel (uvm);

    // B. Offset in x direction to the right.
    xzero += RD.hg->width();
    spatOff = { xzero, 0.0, 0.0 };
    auto vvm = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
    vvm->set_parent (v1.get_id());
    vvm->setScalarData (&(RD.v));
    vvm->zScale.set_params (0.2f, 0.0f);
    vvm->addLabel ("Population v", { -0.2f, RD.ellipse_b*-1.4f, 0.01f }, mplot::TextFeatures(0.1f, 48, mplot::colour::white));
    vvm->finalize();
    auto vvmp = v1.addVisualModel (vvm);

    // Start the loop
    bool finished = false;
    while (finished == false) {
        // Step the model
        RD.step();

        if ((RD.stepCount % plotevery) == 0) {
            // These two lines update the data for the two hex grids. That leads to
            // the CPU recomputing the OpenGL vertices for the visualizations.
            uvmp->updateData (&(RD.u));
            uvmp->clearAutoscaleColour();

            vvmp->updateData (&(RD.v));
            vvmp->clearAutoscaleColour();

            if (saveplots) {
                if (vidframes) {
                    savePngs (logpath, "lv", framecount, v1);
                    ++framecount;
                } else {
                    savePngs (logpath, "lv", RD.stepCount, v1);
                }
            }
        }

        // rendering the graphics. After each simulation step, check if enough time
        // has elapsed for it to be necessary to call v1.render().
        steady_clock::duration sincerender = steady_clock::now() - lastrender;
        if (duration_cast<milliseconds>(sincerender).count() > 17) { // 17 is about 60 Hz
            v1.poll();
            v1.render();
            lastrender = steady_clock::now();
        }

        // Save data every 'logevery' steps
        if ((RD.stepCount % logevery) == 0) { RD.save(); }

        if ((RD.stepCount % 10000) == 0) { std::cout << "Sim steps computed: " << RD.stepCount << std::endl; }

        if (RD.stepCount > steps) { finished = true; }
    }

    // Before saving the json, we'll place any additional useful info
    // in there, such as the F. If float_width is 4, then
    // results were computed with single precision, if 8, then double
    // precision was used. Also save various parameters from the RD system.
    conf.set ("float_width", (std::uint32_t)sizeof(FLT));
    std::string tnow = mplot::tools::timeNow();
    conf.set ("sim_ran_at_time", tnow.substr(0,tnow.size()-1));
    conf.set ("hextohex_d", RD.hextohex_d);
    conf.set ("dt", RD.get_dt());
    // Store the binary name and command argument into root, too.
    if (argc > 0) { conf.set("argv0", argv[0]); }
    if (argc > 1) { conf.set("argv1", argv[1]); }

    // We'll save a copy of the parameters for the simulation in the log directory as params.json
    const std::string paramsCopy = logpath + "/params.json";
    conf.write (paramsCopy);
    if (conf.ready == false) {
        std::cerr << "Warning: Something went wrong writing a copy of the params.json: "
                  << conf.emsg << std::endl;
    }

    std::cout << "Ctrl-c or press Ctrl-q in graphics window to exit.\n";
    v1.keepOpen();

    return 0;
};
