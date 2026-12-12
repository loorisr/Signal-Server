#include <algorithm>
#include <cstdlib>
#include <stdio.h>
#include <math.h>
#include <atomic>
#include "../main.hh"
#include "los.hh"
#include "cost.hh"
#include "ecc33.hh"
#include "ericsson.hh"
#include "fspl.hh"
#include "hata.hh"
#include "itwom3.0.hh"
#include "include/itm.h"
#include "include/Enums.h"
#include "sui.hh"
#include "pel.hh"
#include "egli.hh"
#include "soil.hh"
#include "../geo.hh"
#include <spdlog/spdlog.h>
#include <vector>
#include <limits.h>

//#define MIN(a,b) (((a)<(b))?(a):(b))
//#define MAX(a,b) (((a)>(b))?(a):(b))

namespace {
	//bool ***processed; //unused

    // Storage for processing threads
    std::vector<std::thread> threads;

    // Storage for processing thread futures
    std::vector<std::future<void *>> futures;

    // Thread progress vector
    std::vector<progress_t> thread_progress;

    // Global ray angles, built once so a pixel can be assigned deterministically
    // to the same ray regardless of how work is split across threads.
    std::vector<float> ray_angles;

    // owner_map[x * dem_width_px + y] = global index of the first ray that
    // reaches this pixel in the sequential ray order.  This makes the
    // multi-threaded result identical to the single-threaded one.
    std::vector<int32_t> owner_map;

    // Ray currently being processed by this worker (thread-local).
    thread_local int current_ray_index = -1;

    // Dynamic work queue: threads pull the next global ray index.  Ownership
    // is already fixed by owner_map, so the order does not affect the output.
    std::atomic<int> next_ray_index{0};
    int total_ray_count = 0;

	// Check whether this pixel belongs to the ray currently being processed.
	// Also returns the DEM pixel coordinates so the caller does not have to
	// recompute them when storing the result.
	bool can_process(float lat, float lon, int &x_out, int &y_out)
	{
		int x = (int)rint(ppd  * (lat - dem_min_lat));
		int y = (int)rint(ppd * (lon - dem_min_lon));

		if (x < 0 || x >= dem_height_px || y < 0 || y >= dem_width_px)
			return false;

		x_out = x;
		y_out = y;

		/* The owner map gives the first ray that reaches this pixel.  A ray
		 * can cross the same pixel more than once (adjacent path samples
		 * round to the same cell); keep only the first crossing by
		 * invalidating the entry after it has been claimed. */
		int32_t &owner = owner_map[(size_t)x * dem_width_px + y];
		if (owner == current_ray_index) {
			owner = -2;
			return true;
		}
		return false;
	}

	/* Compute the pixels crossed by rays [first, last) into per-ray lists.
	 * Runs on worker threads; the lists are merged in global ray order by
	 * build_owner_map() so the ownership is deterministic. */
	struct RayPixel {
		int32_t idx;      /* x * dem_width_px + y */
		float distance;   /* path.distance of the sample */
	};

	void collect_ray_pixels(struct site source, int first, int last,
	                        std::vector<std::vector<RayPixel>> &ray_pixels)
	{
		for (int r = first; r < last; ++r) {
			coord point = getPointAtDistance({source.lat, source.lon},
			                                 max_range, ray_angles[r]);
			site edge;
			edge.lat = point.lat;
			edge.lon = point.lon;
			edge.alt = altitudeLR;

			ReadPath(source, edge, false);   /* coordinates only */

			std::vector<RayPixel> &pixels = ray_pixels[r];
			pixels.clear();
			pixels.reserve((size_t)MAX(path.length - 2, 0));

			for (int y = 2; y < path.length - 1; ++y) {
				int x  = (int)rint(ppd * (path.lat[y] - dem_min_lat));
				int yy = (int)rint(ppd * (path.lon[y] - dem_min_lon));
				if (x < 0 || x >= dem_height_px || yy < 0 || yy >= dem_width_px)
					continue;
				pixels.push_back({(int32_t)((size_t)x * dem_width_px + yy),
				                  path.distance[y]});
			}
		}
	}

	/* Assign every pixel to the first ray that reaches it in the global ray
	 * order.  The path sampling is parallel, but the merge is sequential and
	 * ordered, so the result is identical to the old single-threaded pass. */
	void build_owner_map(struct site source, int total_rays)
	{
		owner_map.assign((size_t)dem_height_px * dem_width_px, -1);

		std::vector<std::vector<RayPixel>> ray_pixels((size_t)total_rays);

		const int workers = MAX(1, number_threads);
		const int base = total_rays / workers;
		const int remainder = total_rays % workers;

		std::vector<std::future<void>> futures;
		futures.reserve((size_t)workers);

		int first = 0;
		for (int w = 0; w < workers; ++w) {
			const int count = base + (w < remainder ? 1 : 0);
			if (count > 0)
				futures.push_back(std::async(std::launch::async,
					collect_ray_pixels, source, first, first + count,
					std::ref(ray_pixels)));
			first += count;
		}

		for (auto &f : futures)
			f.get();

		/* Merge in global ray order: the first ray wins.  This replays the
		 * sequential PlotPropPath() loop exactly, including its stop
		 * condition: a ray stops after the first pixel it processes beyond
		 * max_range, so it must not own the pixels it never reaches (they
		 * stay available to later rays, as in the original code). */
		for (int r = 0; r < total_rays; ++r) {
			float distance = 0.0f;
			for (const RayPixel &p : ray_pixels[(size_t)r]) {
				if (distance > max_range)
					break;
				if (owner_map[(size_t)p.idx] < 0) {
					owner_map[(size_t)p.idx] = r;
					distance = p.distance;
				}
			}
		}
	}

    // Compute one angular slice of the propagation radius.
    void* radiusPropagation(progress_t &progress, void *parameters)
    {
        // Create a prop radius from our parameters
        PropagationRadius *r = (PropagationRadius*)parameters;
        // Thread buffer allocation

		/* elev and path are allocated dynamically by ReadPath on first call */

        spdlog::debug("Starting radius worker {}, {:d} ppd", progress.id, ppd);

        progress.total.store(total_ray_count);
        progress.count.store(0);

        site edge;
        edge.alt = altitudeLR;

        for (;;) {
            const int ray = next_ray_index.fetch_add(1, std::memory_order_relaxed);
            if (ray >= total_ray_count)
                break;

            const float rad = ray_angles[ray];

            // Get coordinates of point on circle
            coord point = getPointAtDistance({r->source.lat, r->source.lon}, max_range, rad);
            // Create site for prop path
            edge.lat = point.lat;
            edge.lon = point.lon;

            // Plot
            if (prop_model == LOS) {
                current_ray_index = -1;
                PlotLOSPath(r->source, edge);
            } else {
                current_ray_index = ray;
                PlotPropPath(r->source, edge);
            }

            progress.count++;
        }

        current_ray_index = -1;

        // Free the buffers we made earlier
        free_elev();
        free_path();

        return NULL;
    }
}

/* Knife-edge diffraction loss (dB) of the TX-RX profile
 * elev[2 .. np+2] (spacing elev[1] m, heights AMSL), by the Bullington
 * method of ITU-R P.526-15 section 4.5.1: the terrain is replaced by one
 * equivalent knife edge, on a 4/3 earth.  tx_h / rx_h: antenna heights
 * above ground (m).
 *
 * This replaces an ad-hoc formula that added 3 dB to every line-of-sight
 * pixel and divided an angle in degrees by a wavelength. */
float ked(float freq_mhz, float tx_h, float rx_h, int np)
{
	if (np < 2 || elev[1] <= 0.0f)
		return 0.0f;

	const double ce = 1.0 / (FOUR_THIRDS * EARTHRADIUS / 1000.0);	/* 1/km */
	const double lambda = 299.792458 / freq_mhz;			/* m */
	const double xi = elev[1] / 1000.0;				/* km */
	const double d = np * xi;					/* km */
	const double hts = elev[2] + tx_h;
	const double hrs = elev[np + 2] + rx_h;

	/* Highest slope from the TX, and slope of the TX-RX line (m/km). */
	double stim = -1e30;
	for (int i = 1; i < np; i++) {
		const double di = i * xi;
		const double hi = elev[i + 2] + 500.0 * ce * di * (d - di);
		stim = std::max(stim, (hi - hts) / di);
	}
	const double str = (hrs - hts) / d;

	double nu;
	if (stim < str) {
		/* Line of sight: highest diffraction parameter of the profile. */
		nu = -1e30;
		for (int i = 1; i < np; i++) {
			const double di = i * xi;
			const double hi = elev[i + 2] + 500.0 * ce * di * (d - di);
			const double clr = hi - (hts * (d - di) + hrs * di) / d;
			nu = std::max(nu, clr * sqrt(0.002 * d / (lambda * di * (d - di))));
		}
	} else {
		/* Transhorizon: equivalent edge where the TX and RX slopes meet. */
		double srim = -1e30;
		for (int i = 1; i < np; i++) {
			const double di = i * xi;
			const double hi = elev[i + 2] + 500.0 * ce * di * (d - di);
			srim = std::max(srim, (hi - hrs) / (d - di));
		}
		const double db = (hrs - hts + srim * d) / (stim + srim);
		nu = (hts + stim * db - (hts * (d - db) + hrs * db) / d)
		     * sqrt(0.002 * d / (lambda * db * (d - db)));
	}

	/* Knife-edge loss J(nu), ITU-R P.526 eq. (31), zero below nu = -0.78 */
	const double luc = (nu > -0.78)
		? 6.9 + 20.0 * log10(sqrt((nu - 0.1) * (nu - 0.1) + 1.0) + nu - 0.1)
		: 0.0;

	/* Bullington correction for the path length */
	return (float)(luc + (1.0 - exp(-luc / 6.0)) * (10.0 + 0.02 * d));
}

/* -ked is for the empirical / free-space models: the ITM family already
 * models diffraction, and LOS has no loss. */
bool ked_applies(PropModel model)
{
	return knifeedge && model != ITM_P2P && model != ITM_LR && model != LOS &&
	       model != ITWOM_3 && model != ITM_NTIA;
}

// Mark line-of-sight points along the source-to-destination path.
void PlotLOSPath(struct site source, struct site destination)
{
    /* This function analyzes the path between the source and
       destination locations. It determines which points along
       the path have line-of-sight visibility to the source: a point is
       visible when its elevation angle, as seen from the transmitter, is
       higher than that of every terrain point before it on the path.

       The angles are compared through their cosines (law of cosines on
       the triangle transmitter / earth centre / point):

           cos = (tx^2 + d^2 - h^2) / (2 tx d)

       a smaller cosine being a higher elevation angle.  tx^2 - h^2 is
       evaluated as (tx - h)(tx + h) with the height difference taken
       before the earth radius is added: in single precision the squares
       (~4e13) would otherwise swallow both d^2 and sub-metre heights. */

    ReadPath(source, destination);

    const float tx_height = source.alt + path.elevation[0];   /* AMSL */
    const float tx_alt = EARTHRADIUS + tx_height;
    const float two_r = 2.0f * EARTHRADIUS;

    /* Lowest cosine (= highest elevation angle) of the terrain seen so far. */
    float min_cos_terrain = 2.0f;
    float distance = 0.0f;

    for (int y = 1; (y < (path.length - 1)) && distance <= max_range; y++) {
        distance = path.distance[y];
        if (distance <= 0.0f)
            continue;

        const float inv = 1.0f / (2.0f * tx_alt * distance);
        const float d2 = distance * distance;

        const float rx_height = destination.alt + path.elevation[y];
        const float cos_rcvr_angle =
            ((tx_height - rx_height) * (two_r + tx_height + rx_height) + d2) * inv;

        if (cos_rcvr_angle < min_cos_terrain)
            PutSignal(path.lat[y], path.lon[y], 200);

        /* As before, the first samples next to the transmitter are not
           treated as obstructions. */
        if (y >= 2) {
            const float test_height = path.elevation[y] + clutter;
            const float cos_test_angle =
                ((tx_height - test_height) * (two_r + tx_height + test_height) + d2) * inv;
            if (cos_test_angle < min_cos_terrain)
                min_cos_terrain = cos_test_angle;
        }
    }
}

// Select and run the configured propagation model for the current path.
float computeLoss(PropModel model, float tx_alt, float rx_alt, float tx_eff_alt,
                   float dm, PropagationMode &mode, int &errnum)
{
    if (debug) cnt_computeLoss++;
    float loss = 0.0;
    float dkm = dm / 1000.0;

    /* Antenna heights for the empirical models: the base station effective
     * height above the receiver ground, and the mobile height above its own
     * ground.  The receiver height used to be its altitude AMSL (ground +
     * antenna), which made the mobile-antenna corrections of Hata & co. tens
     * of dB too optimistic on high ground.  Both are kept >= 1 m (log10). */
    const float h_b = std::max(tx_eff_alt, 1.0f);
    const float h_m = std::max(rx_alt, 1.0f);

    switch (model) {
    case ITM_LR:
        point_to_point_ITM(tx_alt, rx_alt,
                           LR.eps_dielect, LR.sgm_conductivity, LR.eno_ns_surfref,
                           LR.frq_mhz, LR.radio_climate, LR.pol, LR.conf, LR.rel,
                           loss, mode, errnum);
        break;
    case ITM_NTIA:
        {
            long warnings = 0;

            errnum = ITM_P2P_CR(tx_alt, rx_alt, elev, LR.radio_climate, LR.eno_ns_surfref,
                                LR.frq_mhz, LR.pol, LR.eps_dielect, LR.sgm_conductivity,
                                MDVAR__SINGLE_MESSAGE_MODE, LR.conf * 100.0, LR.rel * 100.0,
                                &loss, &warnings);
            mode = PROP_MODE_NONE;
        }
        break;
    case HATA:
        loss = HATApathLoss(LR.frq_mhz, h_b, h_m, dkm, pmenv);
        break;
    case ECC33:
        loss = ECC33pathLoss(LR.frq_mhz, h_b, h_m, dkm, pmenv);
        break;
    case SUI:
        loss = SUIpathLoss(LR.frq_mhz, h_b, h_m, dkm, pmenv);
        break;
    case COST231_HATA:
        loss = COST231pathLoss(LR.frq_mhz, h_b, h_m, dkm, pmenv);
        break;
    case ITU_R:
        loss = FSPLpathLoss(LR.frq_mhz, dkm, false);
        break;
    case ITWOM_3:
        point_to_point(tx_alt, rx_alt,
                       LR.eps_dielect, LR.sgm_conductivity, LR.eno_ns_surfref,
                       LR.frq_mhz, LR.radio_climate, LR.pol, LR.conf, LR.rel,
                       loss, mode, errnum);
        break;
    case ERICSSON:
        loss = EricssonpathLoss(LR.frq_mhz, h_b, h_m, dkm, pmenv);
        break;
    case PLANE_EARTH:
        loss = PlaneEarthLoss(dkm, h_b, h_m);
        break;
    case ELGI_V_U:
        loss = EgliPathLoss(LR.frq_mhz, h_b, h_m, dkm);
        break;
    case SOIL:
        loss = SoilPathLoss(LR.frq_mhz, dkm, LR.eps_dielect);
        break;
    default:
        spdlog::warn("Defaulting to ITM propagation model");
        point_to_point_ITM(tx_alt, rx_alt,
                           LR.eps_dielect, LR.sgm_conductivity, LR.eno_ns_surfref,
                           LR.frq_mhz, LR.radio_climate, LR.pol, LR.conf, LR.rel,
                           loss, mode, errnum);
        break;
    }

    return loss;
}

/**
 * Calculate propagation for the points on a line between two coordinates
 *
 * @param source - the source site object
 * @param destination - the destination site object
*/
// Plot the full propagation result for every point along a path.
void PlotPropPath(
    struct site source,
    struct site destination
)
{
	if (debug) cnt_PlotPropPath++;
	int x, y, errnum, azimuth, px, py;
	char block = 0;
	PropagationMode mode = PROP_MODE_NONE;
	float loss, pattern = 0.0,
	    xmtr_alt, dest_alt, xmtr_alt2, dest_alt2,
	    cos_rcvr_angle, cos_test_angle = 0.0, test_alt,
	    elevation = 0.0, distance = 0.0, distance_test,
	    field_strength = 0.0, dBm, diffloss;

	ReadPath(source, destination);
	if (path.length < 4)
		return;		/* radius shorter than 3 DEM pixels: nothing to plot */

	azimuth = rint(Azimuth(source, destination)); // for antenna pattern

	elev[1] = path.distance[2] - path.distance[1]; // distance between samples
    // add clutter
	for (x = 1; x < path.length - 1; x++)
		elev[x + 2] = clutter + path.elevation[x];

	/* Copy ending points without clutter */

	elev[2] = path.elevation[0];
	elev[path.length + 1] = path.elevation[path.length - 1];

	/* The ITM profile for receiver point y is the prefix elev[2..y+2] of
	 * this radial, i.e. path samples 0..y: it ends on the pixel it is
	 * written to.  (It used to end on sample y-1, one step short.)  In -fast mode, per-ray data (horizon angle tables,
	 * prefix sums) is built once here instead of being recomputed for
	 * every receiver point.  The exact mode does not use it. */
	thread_local ITM_ray_ctx ray_ctx;
	ray_ctx.tx_height = source.alt;
	ray_ctx.eno_ns = LR.eno_ns_surfref;
	ray_ctx.fast_horizons = (fast_dh_stride > 0 && prop_model == ITM_LR);
	ray_ctx.build(elev, path.length + 1);

	/* Constant parts of the dBm / field-strength conversions. */
	const float dbm_const = (LR.erp > 0.0f)
		? 30.0f + 10.0f * log10f(LR.erp) + 2.14f : 0.0f;
	const float field_const = (LR.erp > 0.0f)
		? 139.4f + 20.0f * log10f(LR.frq_mhz) + 10.0f * log10f(LR.erp / 1000.0f)
		: 0.0f;


	/* Since the only energy the Longley-Rice model considers
	   reaching the destination is based on what is scattered
	   or deflected from the first obstruction along the path,
	   we first need to find the location and elevation angle
	   of that first obstruction (if it exists).  This is done
	   using a 4/3rds Earth radius to match the model used by
	   Longley-Rice.  This information is required for properly
	   integrating the antenna's elevation pattern into the
	   calculation for overall path loss. */

	xmtr_alt = FOUR_THIRDS_EARTH + source.alt + path.elevation[0];
	xmtr_alt2 = xmtr_alt * xmtr_alt;

	/* Init the precomputed ITM context once for this path; avoids repeating
	 * constant-parameter work (qerfi, complex sqrt, etc.) on every point. */
	const bool fast_itm = (prop_model == ITM_LR);
	ITM_ctx itm_ctx;
	if (fast_itm)
		itm_ctx = ITM_ctx_init(source.alt, LR.eps_dielect, LR.sgm_conductivity,
		                       LR.eno_ns_surfref, LR.frq_mhz, LR.radio_climate,
		                       LR.pol, LR.conf, LR.rel);
	float segment_start_dh = 0.0f;
	float segment_end_dh = 0.0f;
	int segment_start_y = -1;
	int segment_end_y = -1;
	bool interp_segment_active = false;

	/* -fast: the profile analysis of every pixel this ray owns is done first
	 * (same order and delta-h logic as the main loop), then the losses are
	 * computed in batches with lrprop() vectorised (ITM_batch). */
	const bool fast_batch = fast_itm && fast_dh_stride > 0;
	struct BatchPixel {
		int y, px, py;
	};
	thread_local ITM_batch batch;
	thread_local std::vector<BatchPixel> batch_px;
	size_t batch_pos = 0;
	if (fast_batch) {
		batch.clear();
		batch_px.clear();
		float dsel = 0.0f;   /* same stop condition as the main loop */
		for (int yy = 2; yy < path.length - 1 && dsel <= max_range; yy++) {
			int qx, qy;
			if (!can_process(path.lat[yy], path.lon[yy], qx, qy))
				continue;
			batch_px.push_back({yy, qx, qy});
			dsel = path.distance[yy];
			elev[0] = yy;	/* profile = samples 0..yy */

			if (fast_dh_stride > 1 && yy > fast_dh_stride) {
				const bool start_new_segment = (!interp_segment_active || yy >= segment_end_y);

				if (start_new_segment) {
					if (interp_segment_active && yy == segment_end_y) {
						/* delta-h at this anchor was already computed by
						 * the previous look-ahead: reuse it. */
						segment_start_dh = segment_end_dh;
						float dh = segment_start_dh;
						batch.add(itm_ctx, destination.alt, elev, &dh, true, &ray_ctx);
					} else {
						/* Compute actual loss and delta-h at this segment start. */
						batch.add(itm_ctx, destination.alt, elev, &segment_start_dh, false, &ray_ctx);
					}

					const int next_y = MIN(yy + fast_dh_stride, path.length - 2);
					segment_start_y = yy;
					segment_end_y = next_y;

					if (next_y > yy) {
						/* Look ahead: only delta-h is needed at the next anchor. */
						const float saved_elev0 = elev[0];
						elev[0] = next_y;
						segment_end_dh = ITM_delta_h_fast(itm_ctx, destination.alt, elev, &ray_ctx);
						elev[0] = saved_elev0;
						interp_segment_active = true;
					} else {
						interp_segment_active = false;
					}
				} else {
					const float denom = float(segment_end_y - segment_start_y);
					const float t = (denom > 0.0f) ? (float(yy - segment_start_y) / denom) : 0.0f;
					const float interp_dh = segment_start_dh + t * (segment_end_dh - segment_start_dh);
					float dh_for_point = interp_dh;
					batch.add(itm_ctx, destination.alt, elev, &dh_for_point, true, &ray_ctx);
				}
			} else {
				interp_segment_active = false;
				batch.add(itm_ctx, destination.alt, elev, NULL, false, &ray_ctx);
			}
		}
		batch.run();
	}

	for (y = 2; (y < (path.length - 1) && distance <= max_range);  y++) {
		/* Process this point only if it
		   has not already been processed. */
		bool take;
		if (fast_batch) {
			take = (batch_pos < batch_px.size() && batch_px[batch_pos].y == y);
			if (take) {
				px = batch_px[batch_pos].px;
				py = batch_px[batch_pos].py;
			}
		} else {
			take = can_process(path.lat[y], path.lon[y], px, py);
		}
		if (take) {

			distance = path.distance[y];
			dest_alt = FOUR_THIRDS_EARTH + destination.alt + path.elevation[y];
			dest_alt2 = dest_alt * dest_alt;

			/* Calculate the cosine of the elevation of
			   the receiver as seen by the transmitter. */

			cos_rcvr_angle = ((xmtr_alt2) + (distance * distance) - (dest_alt2)) / (2.0 * xmtr_alt * distance);
            cos_rcvr_angle = MIN(1.0, MAX(-1.0, cos_rcvr_angle));

			if (got_elevation_pattern) {
				/* Determine the elevation angle to the first obstruction
				   along the path IF elevation pattern data is available */
				for (x = 2, block = 0; (x < y && block == 0); x++) {
					distance_test = path.distance[x];

					test_alt = FOUR_THIRDS_EARTH + path.elevation[x] + clutter;

					/* Calculate the cosine of the elevation
					   angle of the terrain (test point)
					   as seen by the transmitter. */

					cos_test_angle = ((xmtr_alt2) + (distance_test * distance_test) - (test_alt * test_alt)) / (2.0 * xmtr_alt * distance_test);
                    cos_test_angle = MIN(1.0, MAX(-1.0, cos_test_angle));    

					/* Compare these two angles to determine if
					   an obstruction exists.  Since we're comparing
					   the cosines of these angles rather than
					   the angles themselves, the sense of the
					   following "if" statement is reversed from
					   what it would be if the angles themselves
					   were compared. */

					if (cos_rcvr_angle >= cos_test_angle)
						block = 1;
				}

				if (block)
					elevation = (acos(std::clamp(cos_test_angle, -1.0f, 1.0f)) * RAD2DEG) - 90.0;
				else
					elevation = (acos(std::clamp(cos_rcvr_angle, -1.0f, 1.0f)) * RAD2DEG) - 90.0;
			}

			/* Determine attenuation for each point along the
			   path using a prop model starting at y=2 (number_of_points = 1), the
			   shortest distance terrain can play a role in
			   path loss. */

			elev[0] = y;	/* (number of points - 1): profile = samples 0..y */

			if (fast_batch) {
				if (debug) cnt_computeLoss++;
				loss = batch.loss((int)batch_pos);
				mode = batch.mode((int)batch_pos);
				batch_pos++;
			} else if (fast_itm) {
				if (debug) cnt_computeLoss++;
				if (fast_dh_stride > 1 && y > fast_dh_stride) {
					const bool start_new_segment = (!interp_segment_active || y >= segment_end_y);

					if (start_new_segment) {
						if (interp_segment_active && y == segment_end_y) {
							/* delta-h at this anchor was already computed by
							 * the previous look-ahead: reuse it. */
							segment_start_dh = segment_end_dh;
							float dh = segment_start_dh;
							point_to_point_ITM_fast(itm_ctx, destination.alt, elev, loss, mode, errnum,
							                        &dh, true, &ray_ctx);
						} else {
							/* Compute actual loss and delta-h at this segment start. */
							point_to_point_ITM_fast(itm_ctx, destination.alt, elev, loss, mode, errnum,
							                        &segment_start_dh, false, &ray_ctx);
						}

						const int next_y = MIN(y + fast_dh_stride, path.length - 2);
						segment_start_y = y;
						segment_end_y = next_y;

						if (next_y > y) {
							/* Look ahead: only delta-h is needed at the next anchor. */
							const float saved_elev0 = elev[0];
							elev[0] = next_y;
							segment_end_dh = ITM_delta_h_fast(itm_ctx, destination.alt, elev, &ray_ctx);
							elev[0] = saved_elev0;
							interp_segment_active = true;
						} else {
							interp_segment_active = false;
						}
					} else {
						const float denom = float(segment_end_y - segment_start_y);
						const float t = (denom > 0.0f) ? (float(y - segment_start_y) / denom) : 0.0f;
						const float interp_dh = segment_start_dh + t * (segment_end_dh - segment_start_dh);
						float dh_for_point = interp_dh;
						point_to_point_ITM_fast(itm_ctx, destination.alt, elev, loss, mode, errnum,
						                        &dh_for_point, true, &ray_ctx);
					}
				} else {
					interp_segment_active = false;
					point_to_point_ITM_fast(itm_ctx, destination.alt, elev, loss, mode, errnum,
					                        NULL, false, &ray_ctx);
				}
			} else {
				loss = computeLoss(prop_model, source.alt, destination.alt,
				                   source.alt + path.elevation[0] - path.elevation[y],
				                   distance, mode, errnum);
			}

			if (ked_applies(prop_model)) {
				diffloss = ked(LR.frq_mhz, source.alt, destination.alt, y);
				loss += diffloss;
			}
			//Key stage. Link dB for p2p is returned as 'loss'.


			/* Integrate the antenna's radiation
			   pattern into the overall path loss. */

			x = (int)rint(10.0 * (10.0 - elevation));

			if (x >= 0 && x <= 1000) {
				pattern = LR.antenna_pattern[azimuth][x]; /* already in dB */
				loss -= pattern;
			}

			if (LR.erp != 0.0) {
				if (dbm) {
					/* dBm is based on EIRP (ERP + 2.14).  The pow/log10
					 * pair of the original formula is constant minus loss. */
					dBm = dbm_const - loss;
					PutSignalXY(px, py, dBm);
				}
				else {
					field_strength = field_const - loss;
					PutSignalXY(px, py, field_strength);
				}
			}

			else {
				PutSignalXY(px, py, loss);
			}
		}
	}
}

// Divide a circular plot area into worker slices and render each one.
void PlotPropagationRadius(struct site source)
{
    // Get plot type string
	if (debug) {
        char plotType[32];
        if (LR.erp == 0.0)
            snprintf(plotType, sizeof(plotType), "path loss");
        else if (dbm)
            snprintf(plotType, sizeof(plotType), "signal power level");
        else
            snprintf(plotType, sizeof(plotType), "field strength");
        // Print debug
        spdlog::debug("Plotting {} contours out to a radius of {:.2f} km with Rx antenna(s) at {:.2f} m AGL",
                plotType,
                max_range,
                altitudeLR
        );
	}

    // Optional clutter debug print
	if (clutter > 0.0)
        spdlog::debug("Using {:.2f} meters of ground clutter", clutter);

    // TX site location print
    spdlog::debug("TX site location: {:.6f}N {:.6f}W at {:.2f} m AGL", source.lat, source.lon, source.alt);

    // Get bounding box of plot
    bbox bounds = getCircularBoundingBox( {source.lat, source.lon}, max_range);

    // Calculate plot width & height in degrees
    float plot_width = bounds.upper_right.lon - bounds.lower_left.lon;
    float plot_height = bounds.upper_right.lat - bounds.lower_left.lat; 

    // Ramanujan
    int circle_pixels = (int)ceil(ppd * M_PI / 2.0 * (3.0 * (plot_width + plot_height) - sqrt((3.0 * plot_width + plot_height) * (3.0 * plot_height + plot_width))));

    /* Build the global ray sequence once.  Using the same sequence for any
     * thread count makes the ownership map (and therefore the output)
     * independent of the number of workers. */
    ray_angles.resize(circle_pixels);
    /* Match the historical single-thread angle sequence exactly: the old code
     * used 360 * DEG2RAD (a float) divided by the ray count. */
    const float full_circle_rad = (float)(360.0 * DEG2RAD);
    const float ray_step = full_circle_rad / (float)circle_pixels;
    /* volatile prevents -ffast-math from rewriting the recurrence as i*step,
     * which would round differently from the historical loop. */
    volatile float rad = 0.0f;
    for (int i = 0; i < circle_pixels; i++) {
        ray_angles[i] = rad;
        rad = rad + ray_step;
    }

    // Split the global rays into number_threads contiguous slices
    std::vector<PropagationRadius> radii((size_t)number_threads);
    for (int i = 0; i < number_threads; i++)
        radii[(size_t)i].source = source;

    spdlog::debug("With {} threads and {} total points, rays are distributed dynamically ({:.2f} degree step)",
                  number_threads, circle_pixels, ray_step * RAD2DEG);

    // Size our progress vector appropriately
    thread_progress = std::vector<progress_t>(number_threads);

    /* Pre-compute which ray owns each pixel.  Doing this once reproduces the
     * old single-threaded first-claim order exactly, while allowing the
     * expensive ITM pass to run in parallel. */
    if (prop_model != LOS)
        build_owner_map(source, circle_pixels);

    next_ray_index.store(0, std::memory_order_relaxed);
    total_ray_count = circle_pixels;

    // Start the workers; each one pulls the next ray from the shared queue.
    for (size_t i = 0; i < radii.size(); i++) {
        thread_progress[i].id = (int)i;
        spdlog::debug("Starting calc worker {}", i);
        futures.push_back( std::async( std::launch::async, radiusPropagation, std::ref(thread_progress[i]), &radii[i] ) );
    }

    // Wait for futures to finish
    spdlog::debug("Waiting for threads to finish...");
    for (auto& f : futures)
        f.get();
    futures.clear();
}

// Check whether any terrain point blocks the direct path.
void PlotPath(struct site source, struct site destination)
{
	/* This function analyzes the path between the source and
	   destination locations. */

	char block;
	int x, y;
	float cos_xmtr_angle, cos_test_angle, test_alt;
	float distance, rx_alt, tx_alt;

	ReadPath(source, destination);

	for (y = 1; y < path.length; y++) {
		distance = path.distance[y];
		tx_alt = EARTHRADIUS + source.alt + path.elevation[0];
		rx_alt = EARTHRADIUS + destination.alt + path.elevation[y];

		/* Calculate the cosine of the elevation of the
		   transmitter as seen at the temp rx point. */

		cos_xmtr_angle =
		    ((rx_alt * rx_alt) + (distance * distance) -
		     (tx_alt * tx_alt)) / (2.0 * rx_alt * distance);

		for (x = y - 1, block = 0; x >= 0 && block == 0; x--) {
			distance = path.distance[y] - path.distance[x];
			if (distance == 0.0)
				continue;
			test_alt =
			    EARTHRADIUS + (path.elevation[x] == 0.0
			                   ? path.elevation[x]
			                   : path.elevation[x] + clutter);

			cos_test_angle =
			    ((rx_alt * rx_alt) + (distance * distance) -
			     (test_alt * test_alt)) / (2.0 * rx_alt * distance);

			/* Compare these two angles to determine if
			   an obstruction exists.  Since we're comparing
			   the cosines of these angles rather than
			   the angles themselves, the following "if"
			   statement is reversed from what it would
			   be if the actual angles were compared. */

			if (cos_xmtr_angle >= cos_test_angle)
				block = 1;
		}
	}
}
