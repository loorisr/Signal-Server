/* GDAL must come before any header that defines MAX, because some GDAL
 * versions guard both MIN and MAX under a single #if !defined(MAX) block. */
#include <gdal.h>

#include <algorithm>
#include <cstdlib>
#include <errno.h>
#include <format>
#include <fstream>
#include <future>
#include <math.h>
#include <mutex>
#include <spdlog/spdlog.h>
#include <sstream>
#include <string>
#include <cstring>
#include <sys/stat.h>
#include <unistd.h>
#include <cstdio>

#include "common.hh"
#include "main.hh"

extern float antenna_rotation, antenna_downtilt, antenna_dt_direction;

static std::mutex dem_stats_mutex;

// Load antenna azimuth and elevation pattern files into normalized lookup tables.
int LoadPAT(char *az_filename, char *el_filename)
{
	/* This function reads and processes antenna pattern (.az
		 and .el) files that may correspond in name to previously
		 loaded ss .lrp files or may be user-supplied by cmdline.  */

	int a, b, w, x, y, z, last_index, next_index, span;
	std::string line;
	float az, xx, elevation, amplitude, rotation, valid1, valid2, delta, azimuth[361], azimuth_pattern[361], el_pattern[10001],
			elevation_pattern[361][1001], slant_angle[361], tilt, mechanical_tilt = 0.0, tilt_azimuth, tilt_increment, sum;
	unsigned char read_count[10001];

	rotation = 0.0;

	got_azimuth_pattern = false;
	got_elevation_pattern = false;

	/* Load .az antenna pattern file */
	{
		std::ifstream fd;
		if (az_filename != NULL) {
			fd.open(az_filename);
			if (!fd && errno != ENOENT)
				return errno;
		}

		if (fd.is_open()) {
			spdlog::debug("Antenna Pattern Azimuth File = [{}]", az_filename);

			/* Clear azimuth pattern array */
			std::fill(std::begin(azimuth), std::end(azimuth), 0.0f);
			std::fill(std::begin(read_count), std::begin(read_count) + 361, 0);

			/* Read azimuth pattern rotation
			   in degrees measured clockwise from true North. */

			std::getline(fd, line);
			{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }

			if (antenna_rotation != -1)  // If cmdline override
				rotation = (float)antenna_rotation;
			else
				std::istringstream(line) >> rotation;

			spdlog::debug("Antenna Pattern Rotation = {}", rotation);

			/* Read azimuth (degrees) and corresponding normalized field
			   radiation pattern amplitude (0.0 to 1.0) until EOF. */

			std::getline(fd, line);
			{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }
			std::istringstream(line) >> az >> amplitude;

			do {
				x = (int)rintf(az);

				if (x >= 0 && x <= 360) {
					azimuth[x] += amplitude;
					read_count[x]++;
				}

				if (!std::getline(fd, line))
					break;
				{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }
				std::istringstream(line) >> az >> amplitude;
			} while (true);

			/* Handle 0=360 degree ambiguity */

			if ((read_count[0] == 0) && (read_count[360] != 0)) {
				read_count[0] = read_count[360];
				azimuth[0] = azimuth[360];
			}

			if ((read_count[0] != 0) && (read_count[360] == 0)) {
				read_count[360] = read_count[0];
				azimuth[360] = azimuth[0];
			}

			/* Average pattern values in case more than
			   one was read for each degree of azimuth. */

			for (x = 0; x <= 360; x++) {
				if (read_count[x] > 1) azimuth[x] /= (float)read_count[x];
			}

			/* Interpolate missing azimuths to completely fill the array */

			last_index = -1;
			next_index = -1;

			for (x = 0; x <= 360; x++) {
				if (read_count[x] != 0) {
					if (last_index == -1)
						last_index = x;
					else
						next_index = x;
				}

				if (last_index != -1 && next_index != -1) {
					valid1 = azimuth[last_index];
					valid2 = azimuth[next_index];

					span = next_index - last_index;
					delta = (valid2 - valid1) / (float)span;

					for (y = last_index + 1; y < next_index; y++) azimuth[y] = azimuth[y - 1] + delta;

					last_index = y;
					next_index = -1;
				}
			}

			/* Perform azimuth pattern rotation and load azimuth_pattern[361]
			   with azimuth pattern data in its final form. */

			/* The rotation read from the file is not range-checked:
			   normalise it so that the index stays inside the array. */
			int rot = (int)rintf(rotation) % 360;
			if (rot < 0) rot += 360;

			for (x = 0; x < 360; x++) {
				y = x + rot;

				if (y >= 360) y -= 360;

				azimuth_pattern[y] = azimuth[x];
			}

			azimuth_pattern[360] = azimuth_pattern[0];

			got_azimuth_pattern = true;
		}
	} // az_fd scope

	/* Read and process .el file */

	{
		std::ifstream fd;
		if (el_filename != NULL) {
			fd.open(el_filename);
			if (!fd && errno != ENOENT)
				return errno;
		}

		if (fd.is_open()) {
			spdlog::debug("Antenna Pattern Elevation File = [{}]", el_filename);

			/* Clear elevation pattern array */

			std::fill(std::begin(el_pattern), std::end(el_pattern), 0.0f);
			std::fill(std::begin(read_count), std::end(read_count), 0);

			/* Read mechanical tilt (degrees) and tilt azimuth in degrees
			   measured clockwise from true North. */

			std::getline(fd, line);
			{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }
			std::istringstream(line) >> mechanical_tilt >> tilt_azimuth;

			if (antenna_downtilt != 99.0) {    // If Cmdline override
				if (antenna_dt_direction == -1)  // dt_dir not specified
					tilt_azimuth = rotation;       // use rotation value
				mechanical_tilt = (float)antenna_downtilt;
			}

			if (antenna_dt_direction != -1)  // If Cmdline override
				tilt_azimuth = (float)antenna_dt_direction;

			spdlog::debug("Antenna Pattern Mechamical Downtilt = {}", mechanical_tilt);
			spdlog::debug("Antenna Pattern Mechanical Downtilt Direction = {}", tilt_azimuth);

			/* Read elevation (degrees) and corresponding normalized field
			   radiation pattern amplitude (0.0 to 1.0) until EOF. */

			std::getline(fd, line);
			{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }
			std::istringstream(line) >> elevation >> amplitude;

			do {
				/* Read in normalized radiated field values for every 0.01
				   degrees of elevation between -10.0 and +90.0 degrees */

				x = (int)rintf(100.0f * (elevation + 10.0f));

				if (x >= 0 && x <= 10000) {
					el_pattern[x] += amplitude;
					read_count[x]++;
				}

				if (!std::getline(fd, line))
					break;
				{ auto p = line.find(';'); if (p != std::string::npos) line.erase(p); }
				std::istringstream(line) >> elevation >> amplitude;
			} while (true);

			/* Average the field values in case more than one was read
			   for each 0.01 degrees of elevation. */

			for (x = 0; x <= 10000; x++) {
				if (read_count[x] > 1) el_pattern[x] /= (float)read_count[x];
			}

			/* Interpolate between missing elevations (if any) to completely
			   fill the array and provide radiated field values for every
			   0.01 degrees of elevation. */

			last_index = -1;
			next_index = -1;

			for (x = 0; x <= 10000; x++) {
				if (read_count[x] != 0) {
					if (last_index == -1)
						last_index = x;
					else
						next_index = x;
				}

				if (last_index != -1 && next_index != -1) {
					valid1 = el_pattern[last_index];
					valid2 = el_pattern[next_index];

					span = next_index - last_index;
					delta = (valid2 - valid1) / (float)span;

					for (y = last_index + 1; y < next_index; y++) el_pattern[y] = el_pattern[y - 1] + delta;

					last_index = y;
					next_index = -1;
				}
			}

			/* Fill slant_angle[] array with offset angles based on the
			   antenna's mechanical beam tilt (if any) and tilt direction. */

			if (mechanical_tilt == 0.0) {
				std::fill(std::begin(slant_angle), std::end(slant_angle), 0.0f);
			} else {
				tilt_increment = mechanical_tilt / 90.0;

				for (x = 0; x <= 360; x++) {
					xx = (float)x;
					y = (int)rintf(tilt_azimuth + xx);

					while (y >= 360) y -= 360;
					while (y < 0) y += 360;

					if (x <= 180) slant_angle[y] = -(tilt_increment * (90.0 - xx));
					if (x > 180)  slant_angle[y] = -(tilt_increment * (xx - 270.0));
				}
			}

			slant_angle[360] = slant_angle[0]; /* 360 degree wrap-around */

			for (w = 0; w <= 360; w++) {
				tilt = slant_angle[w];

				/* Convert tilt angle to an array index offset */
				y = (int)rintf(100.0 * tilt);

				/* Copy shifted el_pattern[10001] field values into
				   elevation_pattern[361][1001] at the corresponding azimuth,
				   downsampling (averaging) along the way in chunks of 10. */

				for (x = y, z = 0; z <= 1000; x += 10, z++) {
					for (sum = 0.0, a = 0; a < 10; a++) {
						b = a + x;

						if (b >= 0 && b <= 10000) sum += el_pattern[b];
						if (b < 0)                sum += el_pattern[0];
						if (b > 10000)            sum += el_pattern[10000];
					}

					elevation_pattern[w][z] = sum / 10.0;
				}
			}

			got_elevation_pattern = true;
		}
	} // el_fd scope

	/* Combine the two patterns.  This must also run when only one of the
	   two files exists (an azimuth-only pattern used to be silently
	   ignored because this loop was tied to the .el file). */
	if (got_azimuth_pattern || got_elevation_pattern) {
		for (x = 0; x <= 360; x++) {
			for (y = 0; y <= 1000; y++) {
				elevation = got_elevation_pattern ? elevation_pattern[x][y] : 1.0f;
				az        = got_azimuth_pattern   ? azimuth_pattern[x]      : 1.0f;
				float linear = az * elevation;
				/* Store pre-computed dB value to avoid log10() at every sample.
				 * linear == 0.0 maps to 0.0 dB (no adjustment) to preserve
				 * legacy behaviour for missing/null pattern entries. */
				LR.antenna_pattern[x][y] = (linear > 0.0f) ? 20.0 * log10(linear) : 0.0;
			}
		}
	}
	return 0;
}


/**
 * Load a single Copernicus DSM GeoTIFF COG tile into a free dem[] page.
 *
 * @param tile_lat  Southern latitude of the tile (e.g. 44 for 44N–45N)
 * @param tile_lon  East-positive western edge of tile (e.g. 4 for 4E–5E,
 *                  -73 for 73W–72W). min_lon = tile_lon, max_lon = tile_lon + 1.
 *
 * Filename built from DEM_path:
 *   ppd==3600 → Copernicus_DSM_COG_10_N##_00_?###_00_DEM.tif
 *   otherwise  → Copernicus_DSM_COG_30_N##_00_?###_00_DEM.tif
 *
 * Returns 1 on success, 0 if already loaded, negative errno on error.
 */

/* Decoded-tile cache (-demcache).  A cache file holds the tile exactly as
 * GDAL decoded it for this ppd: a small header then ppd*ppd float32 values.
 * It is only used when it is newer than the source GeoTIFF. */
namespace {
struct DemCacheHeader {
    char magic[8];          /* "SSDEMv1\0" */
    int32_t ppd;
    int32_t reserved;
};

std::string dem_cache_file(const std::string &filename)
{
    return DEM_cache_path + filename + "." + std::to_string(ppd) + ".f32";
}

/* Read the cached tile into buf (ppd*ppd floats).  Returns false if there is
 * no valid, up-to-date cache entry. */
bool dem_cache_read(const std::string &filename, const std::string &src_path, float *buf)
{
    if (DEM_cache_path.empty())
        return false;
    const std::string cpath = dem_cache_file(filename);
    struct stat cst, sst;
    if (stat(cpath.c_str(), &cst) != 0)
        return false;
    if (stat(src_path.c_str(), &sst) == 0 && sst.st_mtime > cst.st_mtime)
        return false;           /* source tile changed since caching */
    const size_t n = (size_t)ppd * ppd;
    if ((size_t)cst.st_size != sizeof(DemCacheHeader) + n * sizeof(float))
        return false;

    FILE *f = fopen(cpath.c_str(), "rb");
    if (!f)
        return false;
    DemCacheHeader h;
    bool ok = fread(&h, sizeof h, 1, f) == 1 &&
              memcmp(h.magic, "SSDEMv1", 8) == 0 && h.ppd == ppd &&
              fread(buf, sizeof(float), n, f) == n;
    fclose(f);
    return ok;
}

/* Store a decoded tile.  Written to a temporary file then renamed, so that
 * concurrent runs never see a partial file. */
void dem_cache_write(const std::string &filename, const float *buf)
{
    if (DEM_cache_path.empty())
        return;
    const std::string cpath = dem_cache_file(filename);
    const std::string tmp = cpath + ".tmp" + std::to_string(getpid());
    FILE *f = fopen(tmp.c_str(), "wb");
    if (!f) {
        spdlog::warn("DEM cache: cannot write {}: {}", tmp, strerror(errno));
        return;
    }
    DemCacheHeader h = {};
    memcpy(h.magic, "SSDEMv1", 8);
    h.ppd = ppd;
    const size_t n = (size_t)ppd * ppd;
    bool ok = fwrite(&h, sizeof h, 1, f) == 1 && fwrite(buf, sizeof(float), n, f) == n;
    ok = (fclose(f) == 0) && ok;
    if (!ok || rename(tmp.c_str(), cpath.c_str()) != 0) {
        spdlog::warn("DEM cache: cannot write {}", cpath);
        unlink(tmp.c_str());
    }
}
} // namespace

// Load a single Copernicus DEM tile into the in-memory terrain buffers.
int LoadCopernicus(int tile_lat, int tile_lon)
{
    /* Build the Copernicus filename. */
    char ew = (tile_lon >= 0) ? 'E' : 'W';
    int  lon_abs = abs(tile_lon);
    char ns = (tile_lat >= 0) ? 'N' : 'S';
    int  lat_abs = abs(tile_lat);
    const char *res_str = (ppd == 3600) ? "10" : "30";

    std::string filename = std::format(
        "Copernicus_DSM_COG_{}_{}{:02d}_00_{}{:03d}_00_DEM.tif",
        res_str, ns, lat_abs, ew, lon_abs);

    std::string path_plus_name = DEM_path + filename;
    float *buf = new float[ppd * ppd];

    if (dem_cache_read(filename, path_plus_name, buf)) {
        spdlog::debug("LoadCopernicus: \"{}\" read from cache", filename);
    } else {
        GDALDatasetH ds = GDALOpen(path_plus_name.c_str(), GA_ReadOnly);
        if (ds == NULL) {
            spdlog::debug("LoadCopernicus: file not found: {}", filename);
            delete[] buf;
            return -ENOENT;
        }

        spdlog::debug("LoadCopernicus: loading \"{}\"...", path_plus_name);

        GDALRasterBandH band = GDALGetRasterBand(ds, 1);

        int src_x = GDALGetRasterXSize(ds);
        int src_y = GDALGetRasterYSize(ds);

        CPLErr err = (CPLErr)GDALRasterIO(band, GF_Read,
                                          0, 0, src_x, src_y,
                                          buf, ppd, ppd,
                                          GDT_Float32, 0, 0);
        GDALClose(ds);

        if (err != CE_None) {
            spdlog::error("LoadCopernicus: RasterIO failed for {}", path_plus_name);
            delete[] buf;
            return -EIO;
        }

        dem_cache_write(filename, buf);
    }

    int gx_base = (tile_lat - dem_min_lat) * ppd;
    int gy_base = (tile_lon - dem_min_lon) * ppd;

    float tile_min_el = 32768, tile_max_el = -32768;

    /* Copernicus tiles are pixel-is-point: row 0 is centred on the north
     * edge (tile_lat + 1) and row r on tile_lat + 1 - r/ppd, i.e. grid row
     * gx_base + ppd - r.  The tile fills rows gx_base+1 .. gx_base+ppd; row
     * gx_base (exactly tile_lat) is row 0 of the tile to the south.
     * (Using ppd - 1 - r shifted the whole terrain one pixel south.) */
    for (int r = 0; r < ppd; r++) {
        int gx = gx_base + (ppd - r);
        std::fill(dem_signal[gx] + gy_base, dem_signal[gx] + gy_base + ppd, SIGNAL_NODATA);
        for (int c = 0; c < ppd; c++) {
            float val = buf[r * ppd + c];
            dem_data[gx][gy_base + c] = val;
            if (val > tile_max_el) tile_max_el = val;
            if (val < tile_min_el) tile_min_el = val;
        }
    }

    delete[] buf;

    {
        std::lock_guard<std::mutex> lock(dem_stats_mutex);
        if (tile_min_el < min_elevation) min_elevation = (int)tile_min_el;
        if (tile_max_el > max_elevation) max_elevation = (int)tile_max_el;
        if ((tile_lat + 1) > max_lat) max_lat = tile_lat + 1;
        if (tile_lat       < min_lat) min_lat = tile_lat;
        if ((tile_lon + 1) > max_lon)   max_lon   = tile_lon + 1;
        if (tile_lon       < min_lon)   min_lon   = tile_lon;
    }

    spdlog::info("LoadCopernicus: loaded {} (el {:.0f}/{:.0f}m, bounds {:.0f}N {:.0f}E → {:.0f}N {:.0f}E)",
                 filename, tile_min_el, tile_max_el,
                 (float)tile_lat, (float)tile_lon,
                 (float)(tile_lat + 1), (float)(tile_lon + 1));

    return 1;
}

/**
 * Load the required Topo data for the given lat/lon box
*/
// Load and stitch all DEM tiles needed to cover the requested region.
int LoadTopoData(bbox region)
{
    spdlog::info("Loading topo data for boundaries: ({:.6f}N, {:.6f}E) to ({:.6f}N, {:.6f}E)",
        region.lower_left.lat,
        region.lower_left.lon,
        region.upper_right.lat,
        region.upper_right.lon
    );

    // TODO: we don't handle loading data around 0/360 W

    // Get the nearest whole number lat/lons based on coords.
    // find_dem_xy() rounds to the nearest pixel centre, so a point less than
    // half a pixel from a whole degree reads a pixel of the neighbouring tile
    // (the first row of the tile to the south, or the first column of the
    // tile to the east).  Widen the region by one pixel on every side so that
    // tile is always loaded.
    const float margin = 1.0f / ppd;
    int r_min_lat = floor(region.lower_left.lat - margin);
    int r_max_lat = ceil(region.upper_right.lat + margin);
    int r_min_lon = floor(region.lower_left.lon - margin);
    int r_max_lon = ceil(region.upper_right.lon + margin);

    int tiles_lat = r_max_lat - r_min_lat;
    int tiles_lon = r_max_lon - r_min_lon;

    // Sanity check
    if (!tiles_lat || !tiles_lon) {
        spdlog::error("Our plot area gave us {} x {} tiles which is invalid!", tiles_lat, tiles_lon);
        exit(1);
    }

    /* Allocate flat DEM arrays now that the bounding box is known */
    alloc_dem(r_min_lat, r_min_lon, tiles_lat, tiles_lon);

    // Load all tiles in parallel — each tile writes to a non-overlapping region of dem_data/dem_signal
    std::vector<std::future<int>> futures;
    futures.reserve(tiles_lat * tiles_lon);
    for (int lon_i = 0; lon_i < tiles_lon; lon_i++) {
        for (int lat_i = 0; lat_i < tiles_lat; lat_i++) {
            int tile_lon = r_min_lon + lon_i;
            int tile_lat = r_min_lat + lat_i;
            spdlog::debug("Queuing topo tile {}N {}E to {}N {}E", tile_lat, tile_lon, tile_lat + 1, tile_lon + 1);
            futures.push_back(std::async(std::launch::async, LoadCopernicus, tile_lat, tile_lon));
        }
    }

    int rc = 0;
    int loaded = 0, missing = 0;
    for (auto& f : futures) {
        int result = f.get();
        if (result > 0)
            loaded++;
        else if (result == -ENOENT)
            missing++;
        else if (result < 0)
            rc = -result;
    }

    /* A missing tile is normal over the sea, but when none at all is found
     * the DEM directory is most likely wrong: say so instead of silently
     * computing over a flat earth. */
    if (loaded == 0 && rc == 0)
        spdlog::warn("No DEM tile found in \"{}\" for this area ({} missing): the terrain is assumed flat, at sea level",
                     DEM_path, missing);
    else if (missing > 0)
        spdlog::info("{} DEM tile(s) not found (assumed to be sea)", missing);

    return rc;
}

