#!/usr/bin/env python
"""
Fresco creates a "simulated observation" of a set of particles.
Particles can be "stars" (point sources emitting light) or "gas" (emitting,
reflecting and/or obscuring light). Gas may also be displayed with contour
lines.
"""

import sys
import os
import argparse

import numpy as np
import numpy.random as npr

import matplotlib.pyplot as plt

from amuse.units import units, nbody_system
from amuse.datamodel import Particles
from amuse.io import read_set_from_file
from amuse.datamodel.rotation import rotate

from amuse_fresco.fresco import (
    evolve_to_age,
    make_image,
    column_density_map,
    initialise_image,
)

try:
    import imageio.v3 as iio
    use_imageio = True
except:
    use_imageio = False


def read_flightpath(filename):
    """
    Read a flight path.
    A flight path file looks like:
        # x y z
        # unit: pc
        0.0 0.0 0.0
        1.0 0.0 0.0
        2.0 0.0 0.0
        3.0 0.0 0.0
    """
    with open(filename, "r") as f:
        f.readline()
        line = f.readline()
        unit = getattr(units, line[7:].strip())
        flightpath = [] | unit
        for line in f:
            x, y, z = map(float, line.split())
            flightpath.append([x, y, z] | unit)
    return flightpath


def fresco_argument_parser(parser=None):
    "Parse command line arguments"
    if parser is None:
        parser = argparse.ArgumentParser(
            formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        )
    parser.add_argument(
        "--filetype",
        dest="filetype",
        default="amuse",
        help="file type, valid are all types AMUSE can read",
    )
    parser.add_argument(
        "-s",
        dest="starsfilename",
        help="file containing stars (optional)",
    )
    parser.add_argument(
        "-g",
        dest="gasfilename",
        help="file containing gas (optional)",
    )
    parser.add_argument(
        "-f",
        dest="followfilename",
        help=(
            "file containing star keys to center on (optional, implies --com)"
        ),
    )
    parser.add_argument(
        "-o",
        dest="imagefilename",
        help="write image to this file",
    )
    parser.add_argument(
        "--imagetype",
        dest="imagetype",
        default="png",
        help="image file type",
    )
    parser.add_argument(
        "-b",
        dest="sourcebands",
        nargs="+",
        default=["u", "b", "v", "r", "i"],
        help=(
            "colour bands to use (choose any of 'u', 'b', 'v', 'r', 'i', "
            "'halpha')"
        ),
    )
    parser.add_argument(
        "-a",
        dest="age",
        default=None,
        type=units.Myr,
        help="age of the stars",
    )
    parser.add_argument(
        "-w",
        dest="width",
        default=5 | units.pc,
        type=units.pc,
        help="image width",
    )
    parser.add_argument(
        "-x",
        dest="plot_axes",
        action="store_true",
        default=False,
        help="plot axes",
    )
    parser.add_argument(
        "--ext",
        dest="calculate_extinction",
        action="store_true",
        default=False,
        help="include extinction by dust",
    )
    parser.add_argument(
        "--seed",
        dest="seed",
        default=1701,
        type=int,
        help="random seed",
    )
    parser.add_argument(
        "--vmax",
        dest="vmax",
        default=None,
        type=float,
        help="vmax value",
    )
    parser.add_argument(
        "--ax",
        dest="angle_x",
        default=0 | units.deg,
        type=units.deg,
        help="Rotation step around x-axis",
    )
    parser.add_argument(
        "--ay",
        dest="angle_y",
        default=0 | units.deg,
        type=units.deg,
        help="Rotation step around y-axis",
    )
    parser.add_argument(
        "--az",
        dest="angle_z",
        default=0 | units.deg,
        type=units.deg,
        help="Rotation step around z-axis",
    )
    parser.add_argument(
        "--frames",
        dest="frames",
        default=1,
        type=int,
        help="Number of frames (>1: rotate around x,y,z)",
    )
    parser.add_argument(
        "--startframe",
        dest="startframe",
        default=0,
        type=int,
        help="Starting frame number",
    )
    parser.add_argument(
        "--px",
        dest="pixels",
        default=2048,
        type=int,
        help="Number of pixels along each axis",
    )
    parser.add_argument(
        "--psf",
        dest="psf_type",
        default="hubble",
        help=(
            "PSF type. Looks for a .fits file of the given name, uses this if "
            "it exists.\n"
            "Otherwise, 'hubble', 'wfc3', 'wfpc2', 'gaussian' and a local PSF "
            "file are valid options."
        ),
    )
    parser.add_argument(
        "--sigma",
        dest="psf_sigma",
        default=1.0,
        type=float,
        help="PSF sigma (only used if PSF type is gaussian)",
    )
    parser.add_argument(
        "--contours",
        dest="contours",
        action="store_true",
        default=False,
        help="Plot gas contour lines",
    )
    parser.add_argument(
        "--com",
        dest="use_com",
        action="store_true",
        default=False,
        help="Center on center of mass",
    )
    parser.add_argument(
        "--xo",
        dest="x_offset",
        default=0.0 | units.pc,
        type=units.pc,
        help="X coordinate of the target",
    )
    parser.add_argument(
        "--yo",
        dest="y_offset",
        default=0.0 | units.pc,
        type=units.pc,
        help="Y coordinate of the target",
    )
    parser.add_argument(
        "--zo",
        dest="z_offset",
        default=0.0 | units.pc,
        type=units.pc,
        help="z coordinate of the target",
    )
    parser.add_argument(
        "--distance",
        default=10.0 | units.pc,
        type=units.pc,
        help="Observer's distance to the target",
    )
    parser.add_argument(
        "--wcs",
        dest="wcs",
        type=str,
        default=None,
        help="Use WCS projection from FITS header",
    )
    parser.add_argument(
        "--mode",
        dest="visualisation_mode",
        default="visual",
        type=str,
        help="Visualisation mode (visual or rgb)",
    )
    parser.add_argument(
        "--flightpath",
        dest="flightpath_file",
        type=str,
        default=None,
        help="Flight path file",
    )
    parser.add_argument(
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="verbose output",
    )
    return parser.parse_args()


def run_fresco():
    """
    Run Fresco (from the command line)
    """
    # Standard settings
    se_code = "Seba"
    length_unit = units.parsec
    dpi = 600
    percentile = 0.9995  # for determining vmax

    # Parse arguments
    args = fresco_argument_parser()

    starsfilename = args.starsfilename
    gasfilename = args.gasfilename
    followfilename = args.followfilename
    imagefilename = args.imagefilename
    imagetype = args.imagetype
    vmax = args.vmax
    filetype = args.filetype
    contours = args.contours
    npr.seed(args.seed)
    plot_axes = args.plot_axes
    angle_x = args.angle_x
    angle_y = args.angle_y
    angle_z = args.angle_z
    sourcebands = args.sourcebands
    psf_type = args.psf_type
    psf_sigma = args.psf_sigma
    distance = -args.distance
    visualisation_mode = args.visualisation_mode
    image_width = args.width
    pixels = args.pixels
    frames = args.frames
    startframe = args.startframe
    verbose = args.verbose
    flightpath_file = args.flightpath_file

    # read flightpath (one viewpoint per line)
    if flightpath_file is not None:
        flightpath = read_flightpath(flightpath_file)
    else:
        flightpath = None

    if visualisation_mode not in ["visual", "rgb"]:
        raise ValueError(f"Invalid visualisation mode: {visualisation_mode}")
    elif visualisation_mode == "rgb":
        # Check if we have exactly 3 source bands
        if len(sourcebands) != 3:
            raise ValueError(
                "RGB visualisation mode requires exactly 3 source bands"
            )

    if args.wcs is not None:
        from astropy.wcs import WCS
        from astropy.io import fits
        with fits.open(args.wcs) as hdul:
            wcs = WCS(hdul[1].header)
    else:
        wcs = None

    if os.path.exists(psf_type):
        psf_file = psf_type
        psf_type = "file"
    else:
        psf_file = None
        psf_type = psf_type.lower()
        if psf_type not in ["hubble", "gaussian"]:
            print(f"Invalid PSF type or file does not exist: {psf_type}")
            sys.exit()
    age = 0 | units.yr if args.age is None else args.age
    stellar_evolution = age > 0 | units.yr
    if followfilename is not None:
        use_com = True
    else:
        use_com = args.use_com
    x_offset = args.x_offset
    y_offset = args.y_offset
    z_offset = args.z_offset
    extinction = args.calculate_extinction

    # sanity check
    if starsfilename is None:
        nostars = True
    elif not os.path.exists(starsfilename):
        nostars = True
    else:
        nostars = False
    if gasfilename is None:
        nogas = True
    elif not os.path.exists(gasfilename):
        nogas = True
    else:
        nogas = False
    if nostars and nogas:
        raise FileNotFoundError("Need at least one of a stars or gas file")

    # Derived settings

    image_size = [pixels, pixels]
    # If the nr of pixels is changed, zoom the PSF accordingly.
    zoom_factor = pixels / 2048.0

    if starsfilename:
        stars = read_set_from_file(
            starsfilename,
            filetype,
        )
        if stellar_evolution and (age > 0 | units.Myr):
            print(f"Calculating luminosity/temperature for {age} old stars...")
            evolve_to_age(stars, age, stellar_evolution=se_code)
        if use_com:
            if followfilename is not None:
                followstars = read_set_from_file(
                    followfilename,
                    filetype,
                )
                center_on_these_stars = followstars.get_intersecting_subset_in(
                    stars,
                )
            else:
                center_on_these_stars = stars
            com = center_on_these_stars.center_of_mass()
            x_offset, y_offset, z_offset = com
        print(f"Centering on ({x_offset}, {y_offset}, {z_offset})")

        # Select only the relevant gas particles (plus a margin)
        # note: the margin should at least be half the PSF width - probably
        # more
        if image_width == "max" | units.pc:
            minx = stars.x.min()
            maxx = stars.x.max()
            miny = stars.y.min()
            maxy = stars.y.max()
            image_width = max(maxx - minx, maxy - miny)
            x_offset = (maxx + minx) / 2
            y_offset = (maxy + miny) / 2
        # stars.x -= x_offset
        # stars.y -= y_offset
        # stars.z -= z_offset
        minx = x_offset - 1.5 * image_width / 2
        maxx = x_offset + 1.5 * image_width / 2
        miny = y_offset - 1.5 * image_width / 2
        maxy = y_offset + 1.5 * image_width / 2
        print(f"Selecting stars within ({minx}, {miny}) and ({maxx}, {maxy})")
        print(f"Initially we have {len(stars)} stars")
        stars = stars[stars.x > minx]
        stars = stars[stars.x < maxx]
        print(f"After X selection, we have {len(stars)} stars")
        stars = stars[stars.y > miny]
        stars = stars[stars.y < maxy]
        print(f"After selection, we have {len(stars)} stars")
    else:
        stars = Particles()

    if gasfilename:
        print(f"Reading gas from {gasfilename}")
        gas = read_set_from_file(
            gasfilename,
            filetype,
        )
        if use_com:
            if stars.is_empty():
                com = gas.center_of_mass()
                x_offset, y_offset, z_offset = com
        # gas.x -= x_offset
        # gas.y -= y_offset
        # gas.z -= z_offset
        # Gadget and Fi disagree on the definition of h_smooth.
        # For gadget, need to divide by 2 to get the Fi value (??)
        # gas.h_smooth *= 0.5
        # gas.radius = gas.h_smooth

        # Select only the relevant gas particles (plus a margin)
        minx = x_offset - 1.1 * image_width / 2
        maxx = x_offset + 1.1 * image_width / 2
        miny = y_offset - 1.1 * image_width / 2
        maxy = y_offset + 1.1 * image_width / 2
        gas_ = gas.select(
            lambda x, y: x > minx and x < maxx and y > miny and y < maxy, ["x", "y"]
        )
        gas = gas_
    else:
        gas = Particles()
    # gas.h_smooth = 0.05 | units.parsec

    # Somehow, the converter influences the image rotation in FiMap?!
    # So, take a fixed converter.
    converter = nbody_system.nbody_to_si(
        stars.total_mass(),
        # stars.total_mass() if not stars.is_empty() else gas.total_mass(),
        image_width,
    )

    # Initialise figure and axes
    fig = initialise_image(
        dpi=dpi,
        image_size=image_size,
        length_unit=length_unit,
        image_width=image_width,
        plot_axes=plot_axes,
        x_offset=x_offset,
        y_offset=y_offset,
        z_offset=z_offset,
        wcs=wcs,
    )
    ax = fig.get_axes()[0]
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()

    if startframe != 0:
        initial_angle_x = (startframe - 1) * angle_x
        initial_angle_y = (startframe - 1) * angle_y
        initial_angle_z = (startframe - 1) * angle_z
        print(
            f"Rotating to initial frame: "
            f"{initial_angle_x} {initial_angle_y} {initial_angle_z}"
        )
        if not stars.is_empty():
            rotate(stars, initial_angle_x, initial_angle_y, initial_angle_z)
        if not gas.is_empty():
            rotate(gas, initial_angle_x, initial_angle_y, initial_angle_z)
    for frame in range(startframe, frames):
        print(
            f"frame {frame}, "
            f"angle: {frame * angle_x.value_in(units.deg)} "
            f"{frame * angle_y.value_in(units.deg)} "
            f"{frame * angle_z.value_in(units.deg)}"
        )
        fig = initialise_image(fig)

        if (frame != 0) or (frames == 1):
            if not stars.is_empty():
                if (
                    angle_x != 0 | units.deg
                    or angle_y != 0 | units.deg
                    or angle_z != 0 | units.deg
                ):
                    print(
                        f"Rotating stars by {angle_x.value_in(units.deg)} "
                        f"{angle_y.value_in(units.deg)} "
                        f"{angle_z.value_in(units.deg)}"
                    )
                    rotate(stars, angle_x, angle_y, angle_z)
            if not gas.is_empty():
                rotate(gas, angle_x, angle_y, angle_z)

        length_unit = x_offset.unit
        origin = [
            x_offset.value_in(length_unit) - 0.5 * image_width.value_in(length_unit),
            y_offset.value_in(length_unit) - 0.5 * image_width.value_in(length_unit),
            z_offset.value_in(length_unit),
        ] | length_unit
        images, vmax = make_image(
            stars=stars if not stars.is_empty() else None,
            gas=gas if not gas.is_empty() else None,
            converter=converter,
            image_width=image_width,
            image_size=image_size,
            percentile=percentile,
            calc_temperature=not hasattr(stars, "temperature"),
            age=age,
            vmax=vmax,
            sourcebands=sourcebands,
            zoom_factor=zoom_factor,
            psf_type=psf_type,
            psf_file=psf_file,
            psf_sigma=psf_sigma,
            return_vmax=True,
            extinction=extinction,
            origin=origin,
            distance=distance,
            visualisation_mode=visualisation_mode,
            flightpath=flightpath,
            verbose=verbose,
        )
        print(f"vmax = {vmax}")

        if flightpath is None:
            number_of_images = 1
        else:
            number_of_images = len(flightpath)
        print("Saving images")
        im = None
        for imagenr in range(number_of_images):
            image = images[imagenr]
            if not stars.is_empty():
                # NOT WORKING
                # print("saving with imageio")
                # if use_imageio:
                #     print(image.dtype, image.shape)
                #     print(image.min(), image.max())
                #     savefilename = (
                #         f"{imagefilename if imagefilename is not None else "test"}"
                #         f"-{imagenr:06d}.{imagetype}"
                #     )
                #     iio.imwrite(
                #         savefilename,
                #         image,
                #         format="png",
                #     )
                #     continue
                try:
                    image_imshow = image / image.max()
                except ValueError as e:
                    print("ValueError", e)
                    image_imshow = image
                if im is None:
                    im = ax.imshow(
                        image_imshow,
                        origin="lower",
                        # extent=[
                        #     xmin,
                        #     xmax,
                        #     ymin,
                        #     ymax,
                        # ],
                        # transform=ax.get_transform("fk5"),
                    )
                else:
                    im.set_data(image_imshow)
                if wcs is not None and plot_axes:
                    ax.coords.grid(True, color="white", ls="solid")
                if contours and not gas.is_empty():
                    gascontours = column_density_map(
                        gas,
                        zoom_factor=zoom_factor,
                        image_width=image_width,
                        image_size=image_size,
                    )
                    gascontours[np.isnan(gascontours)] = 0.0
                    vmax = np.max(gascontours) / 2
                    # vmin = np.min(image[np.where(image > 0.0)])
                    vmin = vmax / 100
                    levels = (
                        10
                        ** (
                            np.linspace(
                                np.log10(vmin),
                                np.log10(vmax),
                                num=5,
                            )
                        )[1:]
                    )
                    # print(vmin, vmax)
                    # print(levels)
                    ax.contour(
                        origin="lower",
                        levels=levels,
                        colors="white",
                        linewidths=0.1,
                        extent=[
                            xmin,
                            xmax,
                            ymin,
                            ymax,
                        ],
                    )
            else:
                image = column_density_map(
                    gas,
                    image_width=image_width,
                    image_size=image_size,
                )
                ax.imshow(
                    image,
                    origin="lower",
                    extent=[
                        xmin,
                        xmax,
                        ymin,
                        ymax,
                    ],
                    cmap="gray",
                )

            if frames > 1:
                savefilename = (
                    f"{imagefilename if imagefilename is not None else "test"}"
                    f"-{frame:06d}.{imagetype}"
                )
            elif number_of_images > 1:
                savefilename = (
                    f"{imagefilename if imagefilename is not None else "test"}"
                    f"-{imagenr:06d}.{imagetype}"
                )
            else:
                savefilename = (
                    f"{imagefilename if imagefilename is not None else "test"}"
                    f".{imagetype}"
                )
            fig.canvas.draw_idle()
            plt.savefig(
                savefilename,
                dpi=dpi,
            )


def main():
    run_fresco()


if __name__ == "__main__":
    main()
    print(
        "------------------\n"
        "\n"
        "Fresco is built on the tools below."
        " If you use Fresco for your publication, please cite the following"
        " references:\n"
        "\n"
        "Fresco:"
        " Steven Rieder & Inti Pelupessy."
        " rieder/Fresco (2019)."
        " doi:10.5281/zenodo.3362342\n"
        "AMUSE:"
        " Simon Portegies Zwart & Steve McMillan."
        " Astrophysical Recipes; The art of AMUSE (2019)."
        " ADS bibcode: 2018araa.book.....P."
        " doi:10.1088/978-0-7503-1320-9\n"
        "Matplotlib:"
        " John D. Hunter."
        " Matplotlib: A 2D Graphics Environment."
        " doi:10.1109/MCSE.2007.55\n"
        "Numpy:"
        " Stéfan van der Walt, S. Chris Colbert and Gaël Varoquaux."
        " The NumPy Array: A Structure for Efficient Numerical Computation."
        " doi:10.1109/MCSE.2011.37\n"
        "Python:"
        " Guido van Rossum."
        " Extending and Embedding the Python Interpreter."
        " May 1995. CWI Report CS-R9527.\n"
    )
