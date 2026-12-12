/* GDAL must come before any header that defines MAX */
#include <gdal.h>
#include <cpl_conv.h>
#include <ogr_srs_api.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <algorithm>
#include <climits>
#include <optional>
#include <string>
#include <vector>

#include "tinycolormap.hpp"

#include <spdlog/spdlog.h>

#include "common.hh"
#include "main.hh"
#include "inputs.hh"
#include "models/los.hh"
#include "outputs.hh"

// Write an RGBA raster to a GeoTIFF.  (west, north) is the outer corner of
// the top-left pixel and pixel_deg the pixel size, both in degrees.
void write_geotiff_rgba(const uint8_t *rgba, int img_width, int img_height, const char *filename,
                        double west, double north, double pixel_deg)
{
    /* Build .tif output path (no fixed-size buffer: long paths were truncated) */
    const std::string tif_path = std::string(filename) + ".tif";
    const char *tif_file = tif_path.c_str();

    GDALDriverH drv = GDALGetDriverByName("GTiff");
    if (drv == NULL) {
        spdlog::error("write_geotiff_rgba: GTiff GDAL driver not available");
        return;
    }

    char *create_opts[] = {
        (char *)"COMPRESS=LZW",
        (char *)"PREDICTOR=2",
        (char *)"TILED=YES",
        (char *)"BLOCKXSIZE=256",
        (char *)"BLOCKYSIZE=256",
        (char *)"INTERLEAVE=PIXEL",
        (char *)"NUM_THREADS=ALL_CPUS",
        NULL
    };
    GDALDatasetH ds = GDALCreate(drv, tif_file, img_width, img_height, 4, GDT_Byte, create_opts);
    if (ds == NULL) {
        spdlog::error("write_geotiff_rgba: failed to create {}", tif_file);
        return;
    }

    double gt[6] = {
        west,
        pixel_deg,
        0.0,
        north,
        0.0,
        -pixel_deg   /* negative → north-up raster */
    };
    GDALSetGeoTransform(ds, gt);

    OGRSpatialReferenceH srs = OSRNewSpatialReference(NULL);
    OSRImportFromEPSG(srs, 4326);
    char *wkt = NULL;
    OSRExportToWkt(srs, &wkt);
    GDALSetProjection(ds, wkt);
    CPLFree(wkt);
    OSRDestroySpatialReference(srs);

    GDALSetRasterColorInterpretation(GDALGetRasterBand(ds, 4), GCI_AlphaBand);

    /* Write interleaved RGBA buffer directly to 4 separate GDAL bands */
    int bandMap[4] = {1, 2, 3, 4};
    CPLErr err = (CPLErr)GDALDatasetRasterIO(ds, GF_Write,
        0, 0, img_width, img_height,
        (void *)rgba, img_width, img_height, GDT_Byte,
        4, bandMap,
        4,              /* nPixelSpace */
        img_width * 4,  /* nLineSpace  */
        1);             /* nBandSpace  */
    if (err != CE_None)
        spdlog::error("write_geotiff_rgba: RasterIO write failed for {}", tif_file);
    else
        spdlog::info("GeoTIFF written: {}", tif_file);

    GDALClose(ds);
}

// Map the configured palette name to a tinycolormap preset.
static tinycolormap::ColormapType get_colormap()
{
	if (color_palette == "parula")    return tinycolormap::ColormapType::Parula;
	if (color_palette == "magma")     return tinycolormap::ColormapType::Magma;
	if (color_palette == "inferno")   return tinycolormap::ColormapType::Inferno;
	if (color_palette == "plasma")    return tinycolormap::ColormapType::Plasma;
	if (color_palette == "viridis")   return tinycolormap::ColormapType::Viridis;
	if (color_palette == "cividis")   return tinycolormap::ColormapType::Cividis;
	if (color_palette == "heat")      return tinycolormap::ColormapType::Heat;
	if (color_palette == "hot")       return tinycolormap::ColormapType::Hot;
	if (color_palette == "turbo")     return tinycolormap::ColormapType::Turbo;
	if (color_palette == "hsv")       return tinycolormap::ColormapType::HSV;
	if (color_palette == "cubehelix") return tinycolormap::ColormapType::Cubehelix;
	if (color_palette == "github")    return tinycolormap::ColormapType::Github;
	if (color_palette == "gray")      return tinycolormap::ColormapType::Gray;
	if (color_palette == "jet")       return tinycolormap::ColormapType::Jet;
	spdlog::warn("Unknown color palette '{}', falling back to heat", color_palette);
	return tinycolormap::ColormapType::Heat;
}

// Render the current signal grid into a GeoTIFF using a classification callback.
template<typename ClassifyFn>
static void render_geotiff(const char *filename,
                            tinycolormap::ColormapType colormap,
                            float scale_min, float scale_max, bool reverse,
                            ClassifyFn classify)
{
	const int width  = (int)((float)ppd * (max_lon - min_lon));
	const int height = (int)((float)ppd * (max_lat - min_lat));
	/* A perfectly flat (or missing) DEM would otherwise divide by zero. */
	const float conversion = (max_elevation > min_elevation)
		? 255.0 / pow((float)(max_elevation - min_elevation), ONE_OVER_GAMMA) : 0.0f;
	const float scale_range = (scale_max > scale_min) ? scale_max - scale_min : 1.0f;

	spdlog::debug("Writing \"{}\" ({} x {} pixmap image)...", filename, width, height);

	if (!geotiff || filename == NULL) return;

	if (width <= 0 || height <= 0) {
		spdlog::error("Nothing to write: the plot area is empty ({} x {} pixels)", width, height);
		return;
	}

	std::vector<uint8_t> rgba((size_t)width * height * 4, 0);
	uint8_t *p = rgba.data();

	const int x_base = (int)rint(ppd * (max_lat - dem_min_lat));
	const int y_base = (int)rint(ppd * (min_lon   - dem_min_lon));

	for (int y = 0; y < height; y++) {
		const int x0 = x_base - y;
		const bool x_ok = (x0 >= 0 && x0 < dem_height_px);
		for (int x = 0; x < width; x++) {
			uint8_t r = 0, g = 0, b = 0, a = 0;
			const int y0 = y_base + x;
			if (x_ok && y0 >= 0 && y0 < dem_width_px) {
				auto sig = classify(dem_signal[x0][y0]);
				if (!sig) {
					if (!ngs) {
						/* Grayscale terrain */
						const float rel_el = std::max(dem_data[x0][y0] - (float)min_elevation, 0.0f);
						unsigned terrain = (unsigned)(0.5 + pow(rel_el, ONE_OVER_GAMMA) * conversion);
						r = g = b = (uint8_t)std::min(terrain, 255u);
						a = 255;
					}
				} else {
					float t = std::clamp((*sig - scale_min) / scale_range, 0.0f, 1.0f);
					if (reverse) t = 1.0 - t;
					auto c = tinycolormap::GetColor(t, colormap);
					r = c.ri(); g = c.gi(); b = c.bi(); a = 255;
				}
			}
			*p++ = r; *p++ = g; *p++ = b; *p++ = a;
		}
	}
	/* Image pixel (col, row) is DEM cell (x_base - row, y_base + col), and a
	 * DEM cell index is the rounded position, i.e. the cell is centred on
	 * dem_min + index / ppd.  Georeference the raster on that exact grid:
	 * using the requested bounds as the image corners shifted the map by
	 * half a pixel and slightly stretched it. */
	const double pixel_deg = 1.0 / (double)ppd;
	const double west  = (double)dem_min_lon + ((double)y_base - 0.5) * pixel_deg;
	const double north = (double)dem_min_lat + ((double)x_base + 0.5) * pixel_deg;
	write_geotiff_rgba(rgba.data(), width, height, filename, west, north, pixel_deg);
}

// Render path-loss contours as a GeoTIFF.
void DoPathLoss(const char *filename)
{
	render_geotiff(filename, get_colormap(), 80.0, 230.0, true,
		[](int sig) -> std::optional<float> {
			if (sig <= 0 || (contour_threshold != 0 && sig > abs(contour_threshold)))
				return std::nullopt;
			return sig;
		});
}

// Render received signal strength as a GeoTIFF.
int DoSigStr(const char *filename)
{
	render_geotiff(filename, get_colormap(), 0.0, 128.0, false,
		[](int sig) -> std::optional<float> {
			/* Negative values are below any plotted level; this also
			 * covers SIGNAL_NODATA (pixels that were never computed).
			 * -rt hides everything weaker than the threshold. */
			if (sig < 0 || (contour_threshold != 0 && sig < contour_threshold))
				return std::nullopt;
			return sig;
		});
	return 0;
}

// Render received power as a GeoTIFF.
void DoRxdPwr(const char *filename)
{
	/* Without -rt (threshold 0) there is no lower bound to scale the colours
	 * on: use a typical receiver noise floor instead of a zero-width scale. */
	const float scale_min = (contour_threshold < 0) ? (float)contour_threshold : -130.0f;
	render_geotiff(filename, get_colormap(),
		scale_min, 0.0, false,
		[](int sig) -> std::optional<float> {
			/* Pixels that were never computed (outside the radius, or
			 * inside a missing DEM tile) must stay transparent. */
			if (sig <= SIGNAL_NODATA || (contour_threshold != 0 && sig < contour_threshold))
				return std::nullopt;
			return sig;
		});
}

// Render line-of-sight coverage as a GeoTIFF.
void DoLOS(const char *filename)
{
	render_geotiff(filename, get_colormap(), 0.0, 1.0, false,
		[](int sig) -> std::optional<float> {
			if (sig <= 0)
				return std::nullopt;
			return sig;
		});
}

// Write a detailed point-to-point path analysis report and optional plot script.
void PathReport(struct site source, struct site destination, const char *name,
		char graph_it, PropModel propmodel, float rxGain)
{
	/* This function writes a PPA Path Report (name.txt) to
	   the filesystem.  If (graph_it == 1), then gnuplot is invoked
	   to generate an appropriate output file indicating the Longley-Rice
	   model loss between the source and destination locations.
	   "filename" is the name assigned to the output file generated
	   by gnuplot.  The filename extension is used to set gnuplot's
	   terminal setting and output file type.  If no extension is
	   found, .png is assumed. */

	int x, y, z, errnum = 0;
	char basename[255], term[30], ext[15], block = 0;
	PropagationMode mode = PROP_MODE_NONE;
	float maxloss = -100000.0, minloss = 100000.0, angle1, angle2,
	    azimuth, pattern = 0.0, patterndB = 0.0,
	    total_loss = 0.0, cos_xmtr_angle, cos_test_angle = 0.0,
	    source_alt, test_alt, dest_alt, source_alt2, dest_alt2,
	    distance, elevation,
	    free_space_loss = 0.0, eirp =
	    0.0, voltage, rxp, power_density;
	FILE *fd = NULL, *fd2 = NULL;

	/* No fixed-size buffer: long output paths used to be truncated. */
	const std::string report_name = std::string(name) + ".txt";

	fd2 = fopen(report_name.c_str(), "w");
	if (fd2 == NULL) {
		spdlog::error("PathReport: cannot open {} for writing: {}", report_name, strerror(errno));
		return;
	}

	fprintf(fd2, "\n\t\t--==[ Path Profile Analysis ]==--\n\n");
	fprintf(fd2, "Transmitter site: Tx\n");

	fprintf(fd2, "Site location: %.4f, %.4f\n", source.lat, source.lon);

	fprintf(fd2, "Ground elevation: %.2f meters AMSL\n", GetElevation(source));
	fprintf(fd2,
		"Antenna height: %.2f meters AGL / %.2f meters AMSL\n",
		source.alt, source.alt + GetElevation(source));

	const float link_distance = Distance(source, destination);

	azimuth = Azimuth(source, destination);
	angle1 = ElevationAngle(source, destination);
	angle2 = ElevationAngle2(source, destination, EARTHRADIUS);

	if (got_azimuth_pattern || got_elevation_pattern) {
		x = (int)rint(10.0 * (10.0 - angle2));

		if (x >= 0 && x <= 1000)
			pattern = LR.antenna_pattern[(int)rint(azimuth)][x]; /* already in dB */

		patterndB = pattern;
	}

	fprintf(fd2, "Distance to Rx: %.2f kilometers\n",
		link_distance / 1000.0);

	fprintf(fd2, "Azimuth to Rx: %.2f degrees grid\n",
		azimuth);


	fprintf(fd2, "Downtilt angle to Rx: %+.4f degrees\n",
		angle1);



	/* Receiver */

	fprintf(fd2, "\nReceiver site: Rx\n");

	fprintf(fd2, "Site location: %.4f, %.4f\n", destination.lat, destination.lon);

	fprintf(fd2, "Ground elevation: %.2f meters AMSL\n", GetElevation(destination));
	fprintf(fd2,
		"Antenna height: %.2f meters AGL / %.2f meters AMSL\n",
		destination.alt, destination.alt + GetElevation(destination));

	fprintf(fd2, "Distance to Rx: %.2f kilometers\n",
		link_distance / 1000.0);

	azimuth = Azimuth(destination, source);

	angle1 = ElevationAngle(destination, source);
	angle2 = ElevationAngle2(destination, source, EARTHRADIUS);

	fprintf(fd2, "Azimuth to Tx: %.2f degrees grid\n", azimuth);


	fprintf(fd2, "Downtilt angle to Tx: %+.4f degrees\n",
		angle1);

	if (LR.frq_mhz > 0.0) {
		fprintf(fd2, "\n\nPropagation model: ");

		switch (propmodel) {
		case ITM_P2P:
		case ITM_LR:
			fprintf(fd2, "Irregular Terrain Model\n");
			break;
		case ITM_NTIA:
			fprintf(fd2, "NTIA Irregular Terrain Model\n");
			break;
		case LOS:
			fprintf(fd2, "Line of sight\n");
			break;
		case HATA:
			fprintf(fd2, "Okumura-Hata\n");
			break;
		case ECC33:
			fprintf(fd2, "ECC33 (ITU-R P.529)\n");
			break;
		case SUI:
			fprintf(fd2, "Stanford University Interim\n");
			break;
		case COST231_HATA:
			fprintf(fd2, "COST231-Hata\n");
			break;
		case ITU_R:
			fprintf(fd2, "Free space path loss (ITU-R.525)\n");
			break;
		case ITWOM_3:
			fprintf(fd2, "ITWOM 3.0\n");
			break;
		case ERICSSON:
			fprintf(fd2, "Ericsson\n");
			break;
		case PLANE_EARTH:
			fprintf(fd2, "Plane Earth\n");
			break;
		case ELGI_V_U:
			fprintf(fd2, "Egli VHF/UHF\n");
			break;
		case SOIL:
			fprintf(fd2, "Soil\n");
			break;
		}

		fprintf(fd2, "Model sub-type: ");

		switch (pmenv) {
		case 1:
			fprintf(fd2, "City / Conservative\n");
			break;
		case 2:
			fprintf(fd2, "Suburban / Average\n");
			break;
		case 3:
			fprintf(fd2, "Rural / Optimistic\n");
			break;
		}
		fprintf(fd2, "Earth's Dielectric Constant: %.3lf\n",
			LR.eps_dielect);
		fprintf(fd2, "Earth's Conductivity: %.3lf Siemens/meter\n",
			LR.sgm_conductivity);
		fprintf(fd2,
			"Atmospheric Bending Constant (N-units): %.3lf ppm\n",
			LR.eno_ns_surfref);
		fprintf(fd2, "Frequency: %.3lf MHz\n", LR.frq_mhz);
		fprintf(fd2, "Radio Climate: %d (", LR.radio_climate);

		switch (LR.radio_climate) {
		case 1:
			fprintf(fd2, "Equatorial");
			break;

		case 2:
			fprintf(fd2, "Continental Subtropical");
			break;

		case 3:
			fprintf(fd2, "Maritime Subtropical");
			break;

		case 4:
			fprintf(fd2, "Desert");
			break;

		case 5:
			fprintf(fd2, "Continental Temperate");
			break;

		case 6:
			fprintf(fd2, "Maritime Temperate, Over Land");
			break;

		case 7:
			fprintf(fd2, "Maritime Temperate, Over Sea");
			break;

		default:
			fprintf(fd2, "Unknown");
		}

		fprintf(fd2, ")\nPolarisation: %d (", LR.pol);

		if (LR.pol == 0)
			fprintf(fd2, "Horizontal");

		if (LR.pol == 1)
			fprintf(fd2, "Vertical");

		fprintf(fd2, ")\nFraction of Situations: %.1lf%c\n",
			LR.conf * 100.0, 37);
		fprintf(fd2, "Fraction of Time: %.1lf%c\n", LR.rel * 100.0, 37);

		if (LR.erp != 0.0) {
			fprintf(fd2, "\nReceiver gain: %.1f dBd / %.1f dBi\n", rxGain, rxGain+2.14);
			fprintf(fd2, "Transmitter ERP plus Receiver gain: ");

			if (LR.erp < 1.0)
				fprintf(fd2, "%.1lf milliwatts",
					1000.0 * LR.erp);

			if (LR.erp >= 1.0 && LR.erp < 10.0)
				fprintf(fd2, "%.1lf Watts", LR.erp);

			if (LR.erp >= 10.0 && LR.erp < 10.0e3)
				fprintf(fd2, "%.0lf Watts", LR.erp);

			if (LR.erp >= 10.0e3)
				fprintf(fd2, "%.3lf kilowatts", LR.erp / 1.0e3);

			dBm = 10.0 * (log10(LR.erp * 1000.0));
			fprintf(fd2, " (%+.2f dBm)\n", dBm);
			fprintf(fd2, "Transmitter ERP minus Receiver gain: %.2f dBm\n", dBm-rxGain);

			/* EIRP = ERP + 2.14 dB */

			fprintf(fd2, "Transmitter EIRP plus Receiver gain: ");

			eirp = LR.erp * 1.636816521;

			if (eirp < 1.0)
				fprintf(fd2, "%.1lf milliwatts", 1000.0 * eirp);

			if (eirp >= 1.0 && eirp < 10.0)
				fprintf(fd2, "%.1lf Watts", eirp);

			if (eirp >= 10.0 && eirp < 10.0e3)
				fprintf(fd2, "%.0lf Watts", eirp);

			if (eirp >= 10.0e3)
				fprintf(fd2, "%.3lf kilowatts", eirp / 1.0e3);

			dBm = 10.0 * (log10(eirp * 1000.0));
			fprintf(fd2, " (%+.2f dBm)\n", dBm);

			// Rx gain
			fprintf(fd2, "Transmitter EIRP minus Receiver gain: %.2f dBm\n", dBm-rxGain);
		}

		fprintf(fd2, "\nSummary for the link between Rx and Tx:\n\n");

		if (patterndB != 0.0)
		        fprintf(fd2, "Rx antenna pattern towards Tx: %.3f (%.2f dB)\n",
				pattern,
				patterndB);

		ReadPath(source, destination);	/* source=TX, destination=RX */

		/* Copy elevations plus clutter along
		   path into the elev[] array. */

		for (x = 1; x < path.length - 1; x++)
			elev[x + 2] =
			    (path.elevation[x] ==
			     0.0 ? path.elevation[x] : (clutter + path.elevation[x]));

		/* Copy ending points without clutter */

		elev[2] = path.elevation[0];
		elev[path.length + 1] = path.elevation[path.length - 1];

		azimuth = rint(Azimuth(source, destination));

		/* Distance between elevation samples (meters): uniform, and the last
		   sample is the exact receiver point (see ReadPath). */
		elev[1] = (path.length > 1) ? path.distance[1] - path.distance[0] : 0.0f;

		/* y runs up to the receiver itself (path.length - 1): the reported
		   loss is the one of the full TX-RX profile.  It used to stop at
		   path.length - 2 with a profile ending on sample y - 1, i.e. 1 to 2
		   samples before the receiver. */
		for (y = 2; y < path.length; y++) {
			distance = path.distance[y];

			source_alt = FOUR_THIRDS_EARTH + source.alt + path.elevation[0];
			dest_alt = FOUR_THIRDS_EARTH + destination.alt +
			    path.elevation[y];
			dest_alt2 = dest_alt * dest_alt;
			source_alt2 = source_alt * source_alt;

			/* Calculate the cosine of the elevation of
			   the receiver as seen by the transmitter. */

			cos_xmtr_angle =
			    ((source_alt2) + (distance * distance) -
			     (dest_alt2)) / (2.0 * source_alt * distance);

			if (got_elevation_pattern) {
				/* If an antenna elevation pattern is available, the
				   following code determines the elevation angle to
				   the first obstruction along the path. */

				for (x = 2, block = 0; x < y && block == 0; x++) {
					distance =  path.distance[y] - path.distance[x];
					test_alt = FOUR_THIRDS_EARTH + path.elevation[x];

					/* Calculate the cosine of the elevation
					   angle of the terrain (test point)
					   as seen by the transmitter. */

					cos_test_angle =
					    ((source_alt2) +
					     (distance * distance) -
					     (test_alt * test_alt)) / (2.0 *
								       source_alt
								       *
								       distance);

					/* Compare these two angles to determine if
					   an obstruction exists.  Since we're comparing
					   the cosines of these angles rather than
					   the angles themselves, the sense of the
					   following "if" statement is reversed from
					   what it would be if the angles themselves
					   were compared. */

					if (cos_xmtr_angle >= cos_test_angle)
						block = 1;
				}

				/* At this point, we have the elevation angle
				   to the first obstruction (if it exists). */
			}

			/* Determine path loss for each point along the
			   path using Longley-Rice's point_to_point mode
			   starting at x=2 (number_of_points = 1), the
			   shortest distance terrain can play a role in
			   path loss. */

			elev[0] = y;	/* (number of points - 1): profile = samples 0..y */

			/* computeLoss() expects the distance in meters (it converts
			   to km itself); passing km made the empirical models
			   (Hata, COST, FSPL...) see a path 1000 times too short. */
			loss = computeLoss(propmodel, source.alt, destination.alt,
			                   source.alt + path.elevation[0] - path.elevation[y],
			                   elev[1] * elev[0],
			                   mode, errnum);
			if (ked_applies(propmodel))
				loss += ked(LR.frq_mhz, source.alt, destination.alt, y);

			if (block)
				elevation =
				    (acos(std::clamp(cos_test_angle, -1.0f, 1.0f)) * RAD2DEG) - 90.0;
			else
				elevation =
				    (acos(std::clamp(cos_xmtr_angle, -1.0f, 1.0f)) * RAD2DEG) - 90.0;

			/* Integrate the antenna's radiation
			   pattern into the overall path loss. */

			x = (int)rint(10.0 * (10.0 - elevation));

			if (x >= 0 && x <= 1000)
				patterndB = LR.antenna_pattern[(int)azimuth][x]; /* already in dB */
			else
				patterndB = 0.0;

			total_loss = loss - patterndB;

			if (total_loss > maxloss)
				maxloss = total_loss;

			if (total_loss < minloss)
				minloss = total_loss;
		}

		distance = link_distance;

		if (distance != 0.0) {
			/* distance is in meters: 32.45 + 20 log(f MHz) + 20 log(d km).
			   (36.6 was the constant for a distance in miles.) */
			free_space_loss =
			    32.45 + (20.0 * log10(LR.frq_mhz)) +
			    (20.0 * log10(distance / 1000.0));
			fprintf(fd2, "Free space path loss: %.2f dB\n",
				free_space_loss);
		}

		fprintf(fd2, "Computed path loss: %.2f dB\n", loss);


        if ((loss * 1.5) < free_space_loss) {
			fprintf(fd2, "Model error! Computed loss of %.1f dB is less than free space loss of %.1f dB. Check your inputs for model %d\n", loss, free_space_loss, propmodel);
			spdlog::error("Model error! Computed loss of {:.1f} dB is less than free space loss of {:.1f} dB. Check your inputs for model {}", loss, free_space_loss, static_cast<int>(propmodel));
			fclose(fd2);
			return;
        }

		if (free_space_loss != 0.0)
			fprintf(fd2,
				"Attenuation due to terrain shielding: %.2f dB\n",
				loss - free_space_loss);

		if (patterndB != 0.0)
		        fprintf(fd2,"Total path loss including Tx antenna pattern: %.2f dB\n",
				total_loss);

		if (LR.erp != 0.0) {
			field_strength =
			    (139.4 + (20.0 * log10(LR.frq_mhz)) - total_loss) +
			    (10.0 * log10(LR.erp / 1000.0));

			/* dBm is referenced to EIRP */

			rxp = eirp / (pow(10.0, (total_loss / 10.0)));
			dBm = 10.0 * (log10(rxp * 1000.0));
			power_density =
			    (eirp /
			     (pow
			      (10.0, (total_loss - free_space_loss) / 10.0)));
			/* divide by 4*PI*distance_in_meters squared
			   (2589988.11 m2 per square mile was only needed when
			   the distance was in miles) */
			power_density /= (4.0 * PI * distance * distance);

			fprintf(fd2, "Field strength at Rx: %.2f dBuV/meter\n",
				field_strength);
			fprintf(fd2, "Signal power level at Rx: %+.2f dBm\n",
				dBm);
			fprintf(fd2,
				"Signal power density at Rx: %+.2f dBW per square meter\n",
				10.0 * log10(power_density));
			voltage =
			    1.0e6 * sqrt(50.0 *
					 (eirp /
					  (pow
					   (10.0,
					    (total_loss - 2.14) / 10.0))));
			fprintf(fd2,
				"Voltage across 50 ohm dipole at Rx: %.2f uV (%.2f dBuV)\n",
				voltage,
				20.0 * log10(voltage));

			voltage =
			    1.0e6 * sqrt(75.0 *
					 (eirp /
					  (pow
					   (10.0,
					    (total_loss - 2.14) / 10.0))));
			fprintf(fd2,
				"Voltage across 75 ohm dipole at Rx: %.2f uV (%.2f dBuV)\n",
				voltage,
				20.0 * log10(voltage));
		}

		if (propmodel == ITM_LR || propmodel == ITM_P2P || propmodel == ITM_NTIA) {
			fprintf(fd2, "Longley-Rice model error number: %d",
				errnum);

			switch (errnum) {
			case 0:
				fprintf(fd2, " (No error)\n");
				break;

			case 1:
				fprintf(fd2,
					"\n  Warning: Some parameters are nearly out of range.\n");
				fprintf(fd2,
					"  Results should be used with caution.\n");
				break;

			case 2:
				fprintf(fd2,
					"\n  Note: Default parameters have been substituted for impossible ones.\n");
				break;

			case 3:
				fprintf(fd2,
					"\n  Warning: A combination of parameters is out of range for this model.\n");
				fprintf(fd2,
					"  Results should be used with caution.\n");
				break;

			default:
				fprintf(fd2,
					"\n  Warning: Some parameters are out of range for this model.\n");
				fprintf(fd2,
					"  Results should be used with caution.\n");
			}
		}

	}

	ObstructionAnalysis(source, destination, LR.frq_mhz, fd2);
	fclose(fd2);

	spdlog::debug("Path loss: {:.1f} dB, Received Power: {:.1f} dBm, Field strength {:.1f} dBuV", loss, dBm, field_strength);

	/* Skip plotting the graph if ONLY a path-loss report is needed. */

	if (graph_it) {
		if (name[0] == '.') {
			/* Default filename and output file type */

			strncpy(basename, "profile", 8);
			strncpy(term, "png", 4);
			strncpy(ext, "png", 4);
		}

		else {
			/* Extract extension and terminal type from "name" */

			ext[0] = 0;
			y = strlen(name);
			strncpy(basename, name, 254);

			for (x = y - 1; x > 0 && name[x] != '.'; x--) ;

			if (x > 0) {	/* Extension found */
				for (z = x + 1; z <= y && (z - (x + 1)) < 10;
				     z++) {
					ext[z - (x + 1)] = tolower(name[z]);
					term[z - (x + 1)] = name[z];
				}

				ext[z - (x + 1)] = 0;	/* Ensure an ending 0 */
				term[z - (x + 1)] = 0;
				basename[x] = 0;
			}
		}

		if (ext[0] == 0) {	/* No extension -- Default is png */
			strncpy(term, "png", 4);
			strncpy(ext, "png", 4);
		}

		/* Either .ps or .postscript may be used
		   as an extension for postscript output. */

		if (strncmp(term, "postscript", 10) == 0)
			strncpy(ext, "ps", 3);

		else if (strncmp(ext, "ps", 2) == 0)
			strncpy(term, "postscript enhanced color", 26);

		fd = fopen("ppa.gp", "w");
		if (fd == NULL) {
			spdlog::error("PathReport: cannot open ppa.gp for writing: {}", strerror(errno));
			return;
		}

		fprintf(fd, "set grid\n");
		fprintf(fd, "set yrange [%2.3f to %2.3f]\n", minloss, maxloss);
		fprintf(fd, "set encoding iso_8859_1\n");
		fprintf(fd, "set term %s\n", term);
		fprintf(fd,
			"set title \"Path Loss Profile Along Path Between Rx and Tx (%.2f%c azimuth)\"\n",
			Azimuth(destination,
							       source), 176);

		fprintf(fd,
			"set xlabel \"Distance Between Rx and Tx (%.2f kilometers)\"\n",
			Distance(destination, source));

		if (got_azimuth_pattern || got_elevation_pattern)
			fprintf(fd,
				"set ylabel \"Total Path Loss (including TX antenna pattern) (dB)");
		else
			fprintf(fd, "set ylabel \"Longley-Rice Path Loss (dB)");

		fprintf(fd, "\"\nset output \"%s.%s\"\n", basename, ext);
		fprintf(fd,
			"plot \"profile.gp\" title \"Path Loss\" with lines\n");

		fclose(fd);

		x = system("gnuplot ppa.gp");
	}

}

// Write profile, clutter, curvature, and Fresnel series data for graphing.
void SeriesData(struct site source, struct site destination, const char *name,
		unsigned char fresnel_plot, unsigned char normalised)
{
	int x;
	char profilename[255], referencename[255], cluttername[255],
	    curvaturename[255], fresnelname[255], fresnel60name[255];
	float a, b, c, height = 0.0, refangle, cangle, maxheight =
	    -100000.0, minheight = 100000.0, lambda = 0.0, f_zone =
	    0.0, fpt6_zone = 0.0, nm = 0.0, nb = 0.0, ed = 0.0, es = 0.0, r =
	    0.0, d = 0.0, d1 = 0.0, terrain, azimuth, distance;
	struct site remote;
	FILE *fd = NULL, *fd1 = NULL, *fd2 = NULL, *fd3 = NULL, *fd4 =
	    NULL, *fd5 = NULL;

	ReadPath(destination, source);
	azimuth = Azimuth(destination, source);
	distance = Distance(destination, source);
	refangle = ElevationAngle(destination, source);
	b = GetElevation(destination) + destination.alt + EARTHRADIUS;

	spdlog::debug("SeriesData: az = {}, dist = {}, ref = {}, b = {}", azimuth, distance, refangle, b);
	
	if (fresnel_plot) {
		lambda = 299792458.0 / (LR.frq_mhz * 1e6);
		d = path.distance[path.length - 1];
	}

	if (normalised) {
		ed = GetElevation(destination);
		es = GetElevation(source);
		nb = -destination.alt - ed;
		nm = (-source.alt - es - nb) / (path.distance[path.length - 1]);
	}

	snprintf(profilename,   sizeof(profilename),   "%s_profile",   name);
	snprintf(referencename, sizeof(referencename), "%s_reference", name);
	snprintf(cluttername,   sizeof(cluttername),   "%s_clutter",   name);
	snprintf(curvaturename, sizeof(curvaturename), "%s_curvature", name);
	snprintf(fresnelname,   sizeof(fresnelname),   "%s_fresnel",   name);
	snprintf(fresnel60name, sizeof(fresnel60name), "%s_fresnel60", name);

	fd = fopen(profilename, "wb");
	if (fd == NULL) { spdlog::error("SeriesData: cannot open {}", profilename); return; }
	if (clutter > 0.0) {
		fd1 = fopen(cluttername, "wb");
		if (fd1 == NULL) { spdlog::error("SeriesData: cannot open {}", cluttername); fclose(fd); return; }
	}
	fd2 = fopen(referencename, "wb");
	if (fd2 == NULL) { spdlog::error("SeriesData: cannot open {}", referencename); fclose(fd); if (fd1) fclose(fd1); return; }
	fd5 = fopen(curvaturename, "wb");
	if (fd5 == NULL) { spdlog::error("SeriesData: cannot open {}", curvaturename); fclose(fd); if (fd1) fclose(fd1); fclose(fd2); return; }

	if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0) && fresnel_plot) {
		fd3 = fopen(fresnelname, "wb");
		if (fd3 == NULL) { spdlog::error("SeriesData: cannot open {}", fresnelname); fclose(fd); if (fd1) fclose(fd1); fclose(fd2); fclose(fd5); return; }
		fd4 = fopen(fresnel60name, "wb");
		if (fd4 == NULL) { spdlog::error("SeriesData: cannot open {}", fresnel60name); fclose(fd); if (fd1) fclose(fd1); fclose(fd2); fclose(fd5); fclose(fd3); return; }
	}

	for (x = 0; x < path.length - 1; x++) {
		remote.lat = path.lat[x];
		remote.lon = path.lon[x];
		remote.alt = 0.0;
		terrain = GetElevation(remote);
		if (x == 0)
			terrain += destination.alt;	/* RX antenna spike */

		a = terrain + EARTHRADIUS;
		cangle = Distance(destination, remote) / EARTHRADIUS;
		c = b * sin(refangle * DEG2RAD + HALFPI) / sin(HALFPI -
							       refangle *
							       DEG2RAD -
							       cangle);
		height = a - c;

		/* Per Fink and Christiansen, Electronics
		 * Engineers' Handbook, 1989:
		 *
		 *   H = sqrt(lamba * d1 * (d - d1)/d)
		 *
		 * where H is the distance from the LOS
		 * path to the first Fresnel zone boundary.
		 */

		if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0)
		    && fresnel_plot) {
			d1 = path.distance[x];
			f_zone = -1.0 * sqrt(lambda * d1 * (d - d1) / d);
			fpt6_zone = f_zone * fzone_clearance;
		}

		if (normalised) {
			r = -(nm * path.distance[x]) - nb;
			height += r;

			if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0)
			    && fresnel_plot) {
				f_zone += r;
				fpt6_zone += r;
			}
		}

		else
			r = 0.0;

		if (height > 0) {
			fprintf(fd, "%.3f %.3f\n", path.distance[x], height);
		}

		if (fd1 != NULL && x > 0 && x < path.length - 2)
			fprintf(fd1, "%.3f %.3f\n", path.distance[x],
				(terrain == 0.0 ? height : (height + clutter)));

		fprintf(fd2, "%.3f %.3f\n", path.distance[x], r);
		fprintf(fd5, "%.3f %.3f\n", path.distance[x], height - terrain);

		if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0)
		    && fresnel_plot) {
			fprintf(fd3, "%.3f %.3f\n", path.distance[x], f_zone);
			fprintf(fd4, "%.3f %.3f\n", path.distance[x], fpt6_zone);

			if (f_zone < minheight)
				minheight = f_zone;
		}

		if ((height + clutter) > maxheight)
			maxheight = height + clutter;

		if (height < minheight)
			minheight = height;

		if (r > maxheight)
			maxheight = r;

	}			// End of loop

	if (normalised)
		r = -(nm * path.distance[path.length - 1]) - nb;
	else
		r = 0.0;

	fprintf(fd, "%.3f %.3f", path.distance[path.length - 1], r);
	fprintf(fd2, "%.3f %.3f", path.distance[path.length - 1], r);

	if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0) && fresnel_plot) {
		fprintf(fd3, "%.3f %.3f", path.distance[path.length - 1], r);
		fprintf(fd4, "%.3f %.3f", path.distance[path.length - 1], r);
	}

	if (r > maxheight)
		maxheight = r;

	if (r < minheight)
		minheight = r;

	fclose(fd);

	if (fd1 != NULL)
		fclose(fd1);

	fclose(fd2);
	fclose(fd5);

	if ((LR.frq_mhz >= 20.0) && (LR.frq_mhz <= 100000.0) && fresnel_plot) {
		fclose(fd3);
		fclose(fd4);
	}

}
