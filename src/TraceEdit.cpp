#include "Trace.h"
#include "TraceInternal.h"

#include "PathFitOps.h"
#include "PathFlatten.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <utility>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

std::vector<std::vector<glm::vec2>> plateContours(const TracePlate& plate) {
	std::vector<std::vector<glm::vec2>> out;
	for (const auto& shape : plate.shapes) {
		auto c = detail::shapeContours(shape);
		out.insert(out.end(), std::make_move_iterator(c.begin()), std::make_move_iterator(c.end()));
	}
	return out;
}

float distToPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly) {
	float best = 1e12f;
	if (poly.size() < 2) {
		return best;
	}
	auto seg = [&](const glm::vec2& a, const glm::vec2& b) {
		const glm::vec2 ab = b - a;
		const float denom = glm::dot(ab, ab) + 1e-8f;
		const float t = std::clamp(glm::dot(p - a, ab) / denom, 0.f, 1.f);
		best = std::min(best, glm::length(p - (a + t * ab)));
	};
	for (size_t i = 1; i < poly.size(); ++i) {
		seg(poly[i - 1], poly[i]);
	}
	seg(poly.back(), poly.front());
	return best;
}

void plateBoundsMm(const TracePlate& plate, glm::vec2& mn, glm::vec2& mx) {
	mn = {1e12f, 1e12f};
	mx = {-1e12f, -1e12f};
	bool any = false;
	for (const auto& shape : plate.shapes) {
		glm::vec2 smn;
		glm::vec2 smx;
		detail::shapeBoundsMm(shape, smn, smx);
		if (smx.x < smn.x) {
			continue;
		}
		if (!any) {
			mn = smn;
			mx = smx;
			any = true;
			continue;
		}
		mn = glm::min(mn, smn);
		mx = glm::max(mx, smx);
	}
}

ecs::CPath offsetBandPath(const ecs::CPath& center, float halfW) {
	const auto pts = path::flattenPath(center, 0.35f);
	if (pts.size() < 2 || halfW < 1e-3f) {
		return {};
	}
	std::vector<glm::vec2> left;
	std::vector<glm::vec2> right;
	left.reserve(pts.size());
	right.reserve(pts.size());
	for (size_t i = 0; i < pts.size(); ++i) {
		glm::vec2 tang{0.f, 0.f};
		if (i + 1 < pts.size()) {
			tang += pts[i + 1] - pts[i];
		}
		if (i > 0) {
			tang += pts[i] - pts[i - 1];
		}
		if (glm::dot(tang, tang) < 1e-8f) {
			tang = {1.f, 0.f};
		}
		tang = glm::normalize(tang);
		const glm::vec2 n{-tang.y, tang.x};
		left.push_back(pts[i] + n * halfW);
		right.push_back(pts[i] - n * halfW);
	}
	std::vector<glm::vec2> band = left;
	for (auto it = right.rbegin(); it != right.rend(); ++it) {
		band.push_back(*it);
	}
	return detail::polyPath(band);
}

float contactTol(const TracePlate& a, const TracePlate& b, float overrideMm) {
	if (overrideMm > 0.f) {
		return overrideMm;
	}
	glm::vec2 amn, amx, bmn, bmx;
	plateBoundsMm(a, amn, amx);
	plateBoundsMm(b, bmn, bmx);
	const float da = glm::length(amx - amn);
	const float db = glm::length(bmx - bmn);
	return std::max(0.6f, 0.035f * std::max(da, db));
}

bool sharesBoundary(const TracePlate& a, const TracePlate& b, float contactMm) {
	const float tol = contactTol(a, b, contactMm);
	const auto ca = plateContours(a);
	const auto cb = plateContours(b);
	if (ca.empty() || cb.empty()) {
		return false;
	}
	glm::vec2 seedB;
	glm::vec2 bmn, bmx;
	plateBoundsMm(b, bmn, bmx);
	seedB = 0.5f * (bmn + bmx);
	if (detail::plateContainsMm(a, seedB)) {
		return true;
	}
	glm::vec2 amn, amx;
	plateBoundsMm(a, amn, amx);
	if (detail::plateContainsMm(b, 0.5f * (amn + amx))) {
		return true;
	}
	for (const auto& ring : ca) {
		for (const auto& p : ring) {
			for (const auto& other : cb) {
				if (distToPoly(p, other) <= tol) {
					return true;
				}
			}
		}
	}
	return false;
}

void collectFitPoints(const TraceStack& stack, int plate, int shape, std::vector<glm::vec2>& pts,
					  std::vector<glm::vec2>& coveredCorners, float contactMm) {
	pts.clear();
	coveredCorners.clear();
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return;
	}
	const TracePlate& selfPlate = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(selfPlate.shapes.size())) {
		return;
	}
	const TraceShape& self = selfPlate.shapes[static_cast<size_t>(shape)];
	const auto own = detail::shapeContours(self);
	for (const auto& c : own) {
		pts.insert(pts.end(), c.begin(), c.end());
	}
	if (pts.empty()) {
		return;
	}
	glm::vec2 smn, smx;
	detail::shapeBoundsMm(self, smn, smx);
	const float selfArea = std::max(1.f, (smx.x - smn.x) * (smx.y - smn.y));
	const float tol = contactTol(selfPlate, selfPlate, contactMm);
	const glm::vec2 corners[4] = {smn, {smx.x, smn.y}, smx, {smn.x, smx.y}};
	for (int j = 0; j < static_cast<int>(stack.plates.size()); ++j) {
		if (j == plate) {
			continue;
		}
		const TracePlate& other = stack.plates[static_cast<size_t>(j)];
		if (!other.included || other.isField || other.empty()) {
			continue;
		}
		if (!sharesBoundary(selfPlate, other, contactMm)) {
			continue;
		}
		const auto oc = plateContours(other);
		for (const auto& ring : oc) {
			for (const auto& p : ring) {
				bool near = false;
				for (const auto& mine : own) {
					if (distToPoly(p, mine) <= tol * 1.6f) {
						near = true;
						break;
					}
				}
				if (near) {
					pts.push_back(p);
				}
			}
		}
		glm::vec2 omn, omx;
		plateBoundsMm(other, omn, omx);
		const float oArea = std::max(1.f, (omx.x - omn.x) * (omx.y - omn.y));
		const glm::vec2 ocid = 0.5f * (omn + omx);
		if (oArea < selfArea * 1.15f &&
			(detail::shapeContainsMm(self, ocid) || sharesBoundary(selfPlate, other, contactMm))) {
			pts.push_back(omn);
			pts.push_back({omx.x, omn.y});
			pts.push_back(omx);
			pts.push_back({omn.x, omx.y});
		}
		for (const auto& corner : corners) {
			if (detail::plateContainsMm(other, corner)) {
				coveredCorners.push_back(corner);
			}
		}
	}
}

bool shouldCompleteUnder(const TracePlate& under, const TraceShape& tagged) {
	glm::vec2 seed = tagged.center;
	float reach = tagged.radius;
	if (tagged.kind == ShapeKind::Rect) {
		seed = 0.5f * (tagged.rectMin + tagged.rectMax);
		reach = 0.5f * glm::length(tagged.rectMax - tagged.rectMin);
	} else if (tagged.kind != ShapeKind::Ellipse && tagged.kind != ShapeKind::Ring &&
			   tagged.kind != ShapeKind::Arc) {
		glm::vec2 mn;
		glm::vec2 mx;
		detail::shapeBoundsMm(tagged, mn, mx);
		seed = 0.5f * (mn + mx);
		reach = 0.5f * glm::length(mx - mn);
	}
	if (reach < 1e-3f) {
		return false;
	}
	if (detail::plateContainsMm(under, seed)) {
		return true;
	}
	float minD = 1e12f;
	for (const auto& c : plateContours(under)) {
		minD = std::min(minD, distToPoly(seed, c));
		for (const auto& p : c) {
			minD = std::min(minD, glm::length(p - seed));
		}
	}
	return minD < reach * 1.2f;
}

bool unionKeepsCoverage(const TraceShape& before, const TraceShape& after) {
	glm::vec2 mn;
	glm::vec2 mx;
	detail::shapeBoundsMm(before, mn, mx);
	if (mx.x <= mn.x || mx.y <= mn.y) {
		return true;
	}
	int samples = 0;
	int inside = 0;
	for (int j = 0; j < 5; ++j) {
		for (int i = 0; i < 5; ++i) {
			const float u = (static_cast<float>(i) + 0.5f) / 5.f;
			const float v = (static_cast<float>(j) + 0.5f) / 5.f;
			const glm::vec2 q{mn.x + u * (mx.x - mn.x), mn.y + v * (mx.y - mn.y)};
			if (!detail::shapeContainsMm(before, q)) {
				continue;
			}
			++samples;
			if (detail::shapeContainsMm(after, q)) {
				++inside;
			}
		}
	}
	return samples < 1 || inside * 4 >= samples * 3;
}

void unionPrimitiveInto(TraceShape& under, const TraceShape& extra) {
	const TraceShape original = under;
	glm::vec2 mn;
	glm::vec2 mx;
	glm::vec2 mn2;
	glm::vec2 mx2;
	detail::shapeBoundsMm(under, mn, mx);
	detail::shapeBoundsMm(extra, mn2, mx2);
	if (mx.x < mn.x || mx2.x < mn2.x) {
		return;
	}
	mn = glm::min(mn, mn2) - glm::vec2{2.f, 2.f};
	mx = glm::max(mx, mx2) + glm::vec2{2.f, 2.f};
	const float spanX = std::max(4.f, mx.x - mn.x);
	const float spanY = std::max(4.f, mx.y - mn.y);
	const float scale = 192.f / std::max(spanX, spanY);
	const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
	const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
	std::vector<uint8_t> fg(static_cast<size_t>(gw * gh), 0);
	for (int y = 0; y < gh; ++y) {
		for (int x = 0; x < gw; ++x) {
			const glm::vec2 q{
				mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
				mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
			if (detail::shapeContainsMm(under, q) || detail::shapeContainsMm(extra, q)) {
				fg[static_cast<size_t>(y * gw + x)] = 1;
			}
		}
	}
	auto loops = detail::marchingLoops(fg, gw, gh);
	std::vector<std::vector<glm::vec2>> rings;
	for (auto& loop : loops) {
		for (auto& p : loop) {
			p.x = mn.x + p.x * spanX / static_cast<float>(gw);
			p.y = mn.y + p.y * spanY / static_cast<float>(gh);
		}
		detail::simplify(loop, std::max(0.15f, 0.35f * spanX / static_cast<float>(gw)));
		if (loop.size() >= 3 && detail::shoelace(loop) > 1.f) {
			rings.push_back(std::move(loop));
		}
	}
	if (rings.empty()) {
		return;
	}
	std::sort(rings.begin(), rings.end(), [](const auto& a, const auto& b) {
		return detail::shoelace(a) > detail::shoelace(b);
	});
	TraceShape next = under;
	const bool wasRound = original.kind == ShapeKind::Ellipse || original.kind == ShapeKind::Ring;
	if (rings.size() == 1 && wasRound) {
		glm::vec2 c;
		float r = 0.f;
		const float area = detail::shoelace(rings[0]);
		const float peri = detail::perimeter(rings[0]);
		const float circ = (4.f * 3.14159265f * area) / (peri * peri + 1e-6f);
		if (circ >= 0.78f && detail::enclosingCircle(rings[0], c, r)) {
			next.kind = ShapeKind::Ellipse;
			next.center = c;
			next.radius = r;
			next.radius2 = r;
			next.evenOdd = 0;
			next.stroked = 0;
			next.path = detail::circlePathMm(c, r);
			if (unionKeepsCoverage(original, next)) {
				under = std::move(next);
			}
			return;
		}
	}
	next.kind = ShapeKind::Path;
	next.stroked = 0;
	next.evenOdd = rings.size() > 1 ? 1 : 0;
	detail::Work work;
	work.w = gw;
	work.h = gh;
	work.drawX = mn.x;
	work.drawY = mn.y;
	work.drawW = spanX;
	work.drawH = spanY;
	TraceSettings ps;
	ps.despeckleArea = 2.f;
	if (!detail::potraceFgToShape(fg, ps, work, next)) {
		next.path = {};
		for (const auto& ring : rings) {
			ecs::CPath piece = detail::polyPath(ring);
			next.path.commands.insert(next.path.commands.end(), piece.commands.begin(),
									  piece.commands.end());
		}
	}
	if (unionKeepsCoverage(original, next)) {
		under = std::move(next);
	}
}

bool contourEdgesClose(const std::vector<glm::vec2>& hole, const TraceShape& tagged, float tol) {
	if (hole.size() < 3) {
		return false;
	}
	const auto tc = detail::shapeContours(tagged);
	if (tc.empty()) {
		return false;
	}
	int near = 0;
	for (const auto& p : hole) {
		for (const auto& ring : tc) {
			if (distToPoly(p, ring) <= tol) {
				++near;
				break;
			}
		}
	}
	return near * 2 >= static_cast<int>(hole.size());
}

bool contourMatchesPrimitive(const std::vector<glm::vec2>& hole, const TraceShape& tagged,
							 float tol) {
	if (hole.size() < 3 || !contourEdgesClose(hole, tagged, tol)) {
		return false;
	}
	const glm::vec2 seed = detail::primitiveSeed(tagged);
	if (detail::pointInPoly(seed, hole)) {
		return true;
	}
	const glm::vec2 mid = detail::contourCentroid(hole);
	return detail::shapeContainsMm(tagged, mid);
}

bool hasMatchingHole(const TraceShape& other, const TraceShape& tagged, float tol) {
	if (!other.evenOdd) {
		return false;
	}
	const auto contours = detail::shapeContours(other);
	if (contours.size() < 2) {
		return false;
	}
	for (size_t i = 1; i < contours.size(); ++i) {
		if (contourMatchesPrimitive(contours[i], tagged, tol)) {
			return true;
		}
	}
	return false;
}

void retargetCut(TraceShape& other, const TraceShape& tagged, float tol) {
	if (tagged.path.empty() || !other.evenOdd) {
		return;
	}
	auto subs = detail::splitSubpaths(other.path);
	if (subs.empty()) {
		other.path = tagged.path;
		other.evenOdd = 1;
		other.kind = ShapeKind::Path;
		return;
	}
	int biggest = 0;
	float bestA = -1.f;
	std::vector<std::vector<glm::vec2>> flat(subs.size());
	for (int i = 0; i < static_cast<int>(subs.size()); ++i) {
		flat[static_cast<size_t>(i)] = path::flattenPath(subs[static_cast<size_t>(i)], 0.35f);
		const float a = detail::shoelace(flat[static_cast<size_t>(i)]);
		if (a > bestA) {
			bestA = a;
			biggest = i;
		}
	}
	ecs::CPath rebuilt;
	for (int i = 0; i < static_cast<int>(subs.size()); ++i) {
		if (i != biggest && contourMatchesPrimitive(flat[static_cast<size_t>(i)], tagged, tol)) {
			continue;
		}
		detail::appendPath(rebuilt, subs[static_cast<size_t>(i)]);
	}
	detail::appendPath(rebuilt, tagged.path);
	other.path = std::move(rebuilt);
	other.evenOdd = 1;
	other.kind = ShapeKind::Path;
}

void retargetCutsWithPrimitive(TraceStack& stack, int plate, int shape, float contactMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return;
	}
	const TracePlate& taggedPlate = stack.plates[static_cast<size_t>(plate)];
	if (taggedPlate.isField || shape < 0 || shape >= static_cast<int>(taggedPlate.shapes.size())) {
		return;
	}
	const TraceShape tagged = taggedPlate.shapes[static_cast<size_t>(shape)];
	if (!detail::isPrimitive(tagged)) {
		return;
	}
	for (int j = 0; j < static_cast<int>(stack.plates.size()); ++j) {
		if (j == plate) {
			continue;
		}
		TracePlate& other = stack.plates[static_cast<size_t>(j)];
		if (other.isField || !other.included || other.empty()) {
			continue;
		}
		const float tol = contactTol(other, taggedPlate, contactMm);
		bool cut = false;
		for (auto& otherShape : other.shapes) {
			if (hasMatchingHole(otherShape, tagged, tol)) {
				retargetCut(otherShape, tagged, tol);
				cut = true;
			}
		}
		if (cut) {
			continue;
		}
		if (j < plate && shouldCompleteUnder(other, tagged)) {
			const float touchTol = contactTol(other, taggedPlate, contactMm);
			int ui = -1;
			for (int si = 0; si < static_cast<int>(other.shapes.size()); ++si) {
				const auto& cand = other.shapes[static_cast<size_t>(si)];
				if (detail::shapeContainsMm(cand, detail::primitiveSeed(tagged)) ||
					detail::shapeContainsMm(tagged, detail::primitiveSeed(cand))) {
					ui = si;
					break;
				}
				const auto own = detail::shapeContours(cand);
				const auto tc = detail::shapeContours(tagged);
				bool touch = false;
				for (const auto& ring : own) {
					for (const auto& p : ring) {
						for (const auto& otherRing : tc) {
							if (distToPoly(p, otherRing) <= touchTol) {
								touch = true;
								break;
							}
						}
						if (touch) {
							break;
						}
					}
					if (touch) {
						break;
					}
				}
				if (touch) {
					ui = si;
					break;
				}
			}
			if (ui >= 0) {
				unionPrimitiveInto(other.shapes[static_cast<size_t>(ui)], tagged);
			}
		}
	}
}

} // namespace

namespace detail {

std::vector<std::vector<glm::vec2>> shapeContours(const TraceShape& shape) {
	return path::flattenPathContours(shape.path, 0.35f);
}

bool pointInContours(const glm::vec2& p, const std::vector<std::vector<glm::vec2>>& contours,
					 bool evenOdd) {
	if (contours.empty()) {
		return false;
	}
	if (evenOdd) {
		if (contours[0].size() >= 3 && pointInPoly(p, contours[0])) {
			for (size_t i = 1; i < contours.size(); ++i) {
				if (contours[i].size() >= 3 && pointInPoly(p, contours[i])) {
					return false;
				}
			}
			return true;
		}
		for (size_t i = 1; i < contours.size(); ++i) {
			if (contours[i].size() >= 3 && !loopInside(contours[i], contours[0]) &&
				pointInPoly(p, contours[i])) {
				return true;
			}
		}
		return false;
	}
	for (const auto& c : contours) {
		if (c.size() >= 3 && pointInPoly(p, c)) {
			return true;
		}
	}
	return false;
}

bool shapeContainsMm(const TraceShape& shape, const glm::vec2& q) {
	if (shape.kind == ShapeKind::Ellipse && shape.radius > 0.f && shape.radius2 > 0.f) {
		const glm::vec2 d = q - shape.center;
		const float xr = d.x / shape.radius;
		const float yr = d.y / shape.radius2;
		return xr * xr + yr * yr <= 1.f + 1e-3f;
	}
	if (shape.kind == ShapeKind::Ring && shape.radius > 0.f) {
		const float d = glm::length(q - shape.center);
		return d <= shape.radius + 1e-3f && d >= shape.radius2 - 1e-3f;
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 mn = glm::min(shape.rectMin, shape.rectMax);
		const glm::vec2 mx = glm::max(shape.rectMin, shape.rectMax);
		return pointInRoundRect(q, mn, mx, shape.cornerRadius);
	}
	if (shape.stroked) {
		const float half = std::max(0.6f, shape.strokeWidth * 0.5f);
		for (const auto& c : shapeContours(shape)) {
			if (distToPoly(q, c) <= half) {
				return true;
			}
		}
		return false;
	}
	return pointInContours(q, shapeContours(shape), shape.evenOdd != 0);
}

bool plateContainsMm(const TracePlate& plate, const glm::vec2& q) {
	for (const auto& shape : plate.shapes) {
		if (shapeContainsMm(shape, q)) {
			return true;
		}
	}
	return false;
}

void shapeBoundsMm(const TraceShape& shape, glm::vec2& mn, glm::vec2& mx) {
	mn = {1e12f, 1e12f};
	mx = {-1e12f, -1e12f};
	if ((shape.kind == ShapeKind::Ellipse || shape.kind == ShapeKind::Ring ||
		 shape.kind == ShapeKind::Arc) &&
		shape.radius > 0.f) {
		const float rx = shape.radius;
		const float ry = shape.radius2 > 0.f ? shape.radius2 : shape.radius;
		mn = shape.center - glm::vec2{rx, ry};
		mx = shape.center + glm::vec2{rx, ry};
		return;
	}
	if (shape.kind == ShapeKind::Rect) {
		mn = glm::min(shape.rectMin, shape.rectMax);
		mx = glm::max(shape.rectMin, shape.rectMax);
		if (mx.x > mn.x && mx.y > mn.y) {
			return;
		}
	}
	for (const auto& c : shapeContours(shape)) {
		for (const auto& p : c) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
	}
}

glm::vec2 primitiveSeed(const TraceShape& shape) {
	if (shape.kind == ShapeKind::Ellipse || shape.kind == ShapeKind::Ring ||
		shape.kind == ShapeKind::Arc || shape.kind == ShapeKind::Star ||
		shape.kind == ShapeKind::Polygon) {
		return shape.center;
	}
	if (shape.kind == ShapeKind::Rect) {
		return 0.5f * (shape.rectMin + shape.rectMax);
	}
	glm::vec2 mn;
	glm::vec2 mx;
	shapeBoundsMm(shape, mn, mx);
	return 0.5f * (mn + mx);
}

void completeSharedBoundaries(TraceStack& stack, float contactMm) {
	for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
		const auto& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.isField) {
			continue;
		}
		for (int s = 0; s < static_cast<int>(plate.shapes.size()); ++s) {
			if (!isPrimitive(plate.shapes[static_cast<size_t>(s)])) {
				continue;
			}
			retargetCutsWithPrimitive(stack, i, s, contactMm);
		}
	}
}

} // namespace detail

void fitSelectionMask(std::vector<uint8_t>& fg, int w, int h, int fitPx) {
	detail::fitMask(fg, w, h, fitPx);
}

bool wand(const rigkit::pixel::Raster& src, const TraceSettings& settings, float seedX, float seedY,
		  float tolerance, TraceShape& outShape, glm::vec4& outColor, float drawX, float drawY,
		  float drawW, float drawH) {
	outShape = {};
	outColor = {0.f, 0.f, 0.f, 1.f};
	if (src.width < 2 || src.height < 2) {
		return false;
	}
	detail::Work img = detail::makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, nullptr);
	if (img.w < 2 || img.h < 2) {
		return false;
	}
	const glm::vec2 seedPx = img.toPx(seedX, seedY);
	const int sx = static_cast<int>(std::round(seedPx.x));
	const int sy = static_cast<int>(std::round(seedPx.y));
	if (sx < 0 || sy < 0 || sx >= img.w || sy >= img.h) {
		return false;
	}

	const uint8_t* seed = img.px(sx, sy);
	const bool clearSeed = seed[3] < 16;
	const float sr = static_cast<float>(seed[0]);
	const float sg = static_cast<float>(seed[1]);
	const float sb = static_cast<float>(seed[2]);
	// 441.68 = max RGB distance (black to white); tolerance scales it.
	const float maxDist = std::clamp(tolerance, 0.f, 1.f) * 441.68f;
	const float maxDist2 = maxDist * maxDist;
	auto matches = [&](const uint8_t* p) {
		if (clearSeed) {
			return p[3] < 16;
		}
		if (p[3] < 16) {
			return false;
		}
		const float dr = static_cast<float>(p[0]) - sr;
		const float dg = static_cast<float>(p[1]) - sg;
		const float db = static_cast<float>(p[2]) - sb;
		return dr * dr + dg * dg + db * db <= maxDist2;
	};

	std::vector<uint8_t> fg(static_cast<size_t>(img.w * img.h), 0);
	std::vector<int> pending;
	pending.push_back(sy * img.w + sx);
	fg[static_cast<size_t>(sy * img.w + sx)] = 1;
	double accR = 0.0;
	double accG = 0.0;
	double accB = 0.0;
	size_t count = 0;
	while (!pending.empty()) {
		const int at = pending.back();
		pending.pop_back();
		const int x = at % img.w;
		const int y = at / img.w;
		const uint8_t* p = img.px(x, y);
		accR += p[0];
		accG += p[1];
		accB += p[2];
		++count;
		const int nbr[4][2] = {{x - 1, y}, {x + 1, y}, {x, y - 1}, {x, y + 1}};
		for (const auto& n : nbr) {
			if (n[0] < 0 || n[1] < 0 || n[0] >= img.w || n[1] >= img.h) {
				continue;
			}
			const int idx = n[1] * img.w + n[0];
			if (fg[static_cast<size_t>(idx)]) {
				continue;
			}
			if (matches(img.px(n[0], n[1]))) {
				fg[static_cast<size_t>(idx)] = 1;
				pending.push_back(idx);
			}
		}
	}

	if (settings.selectFitPx != 0) {
		detail::fitMask(fg, img.w, img.h, settings.selectFitPx);
	}
	TracePlate plate;
	if (settings.classifyShapes) {
		auto loops = detail::marchingLoops(fg, img.w, img.h);
		detail::finishPlate(fg, std::move(loops), settings, img, plate);
	} else {
		detail::outlinePlatePotrace(fg, settings, img, plate);
	}
	if (plate.shapes.empty() || plate.shapes.front().path.empty()) {
		return false;
	}
	// The flood is one island; shapes.front() is the largest if it split.
	outShape = std::move(plate.shapes.front());
	const double n = static_cast<double>(std::max<size_t>(1, count));
	outColor = {static_cast<float>(accR / n / 255.0), static_cast<float>(accG / n / 255.0),
				static_cast<float>(accB / n / 255.0), clearSeed ? 0.f : 1.f};
	return true;
}

int hitPlate(const TraceStack& stack, float x, float y) {
	const glm::vec2 q{x, y};
	for (int i = static_cast<int>(stack.plates.size()) - 1; i >= 0; --i) {
		const auto& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.empty()) {
			continue;
		}
		if (detail::plateContainsMm(plate, q)) {
			return i;
		}
	}
	return -1;
}

int hitShape(const TracePlate& plate, float x, float y) {
	if (!plate.included) {
		return -1;
	}
	const glm::vec2 q{x, y};
	for (int i = static_cast<int>(plate.shapes.size()) - 1; i >= 0; --i) {
		if (detail::shapeContainsMm(plate.shapes[static_cast<size_t>(i)], q)) {
			return i;
		}
	}
	return -1;
}

bool applyShapeKind(TraceStack& stack, int plate, int shape, ShapeKind kind, float cornerRadius,
					bool square, float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (ink.isField || shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	const auto contours = detail::shapeContours(mark);
	std::vector<glm::vec2> pts;
	std::vector<glm::vec2> covered;
	if (kind == ShapeKind::Ellipse || kind == ShapeKind::Stroke || kind == ShapeKind::Line ||
		kind == ShapeKind::Ring) {
		if (!contours.empty()) {
			pts = contours.front();
		}
	} else {
		collectFitPoints(stack, plate, shape, pts, covered, contactTolMm);
		if (pts.empty()) {
			for (const auto& c : contours) {
				pts.insert(pts.end(), c.begin(), c.end());
			}
		}
	}
	if (kind != ShapeKind::Path && kind != ShapeKind::Stroke && kind != ShapeKind::Line &&
		pts.size() < 3) {
		return false;
	}

	if (kind == ShapeKind::Ellipse) {
		if (contours.size() >= 2 && detail::applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			detail::reassignZ(stack);
			return true;
		}
		glm::vec2 c = mark.center;
		float rx = mark.radius;
		float ry = mark.radius2 > 0.f ? mark.radius2 : mark.radius;
		if (rx < 0.1f || ry < 0.1f) {
			float ang = 0.f;
			glm::vec2 mn{};
			glm::vec2 mx{};
			if (detail::minObb(pts, ang, mn, mx) && (mx.x - mn.x) > 1.f && (mx.y - mn.y) > 1.f) {
				const float cx = 0.5f * (mn.x + mx.x);
				const float cy = 0.5f * (mn.y + mx.y);
				const float ics = std::cos(ang);
				const float isn = std::sin(ang);
				c = {cx * ics - cy * isn, cx * isn + cy * ics};
				rx = 0.5f * (mx.x - mn.x);
				ry = 0.5f * (mx.y - mn.y);
				mark.rotation = glm::degrees(ang);
			} else if (!detail::fitCircleLoop(pts, c, rx)) {
				return false;
			} else {
				ry = rx;
			}
		}
		mark.kind = ShapeKind::Ellipse;
		mark.center = c;
		mark.radius = rx;
		mark.radius2 = ry;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = detail::ellipsePathMm(c, rx, ry);
	} else if (kind == ShapeKind::Rect) {
		glm::vec2 mn = pts.front();
		glm::vec2 mx = pts.front();
		for (const auto& p : pts) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
		if (square) {
			detail::squareBounds(mn, mx);
		}
		mark.kind = ShapeKind::Rect;
		mark.rectMin = mn;
		mark.rectMax = mx;
		mark.stroked = 0;
		mark.evenOdd = 0;
		float r = cornerRadius;
		if (r < 0.f) {
			r = detail::estimateCornerRadius(pts, mn, mx, &covered);
		}
		if (r < 0.04f * std::min(mx.x - mn.x, mx.y - mn.y)) {
			r = 0.f;
		}
		mark.cornerRadius = std::clamp(r, 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
		mark.path = detail::roundRectPathMm(mn, mx, mark.cornerRadius);
	} else if (kind == ShapeKind::Line) {
		if (pts.size() < 2) {
			return false;
		}
		glm::vec2 mn = pts.front();
		glm::vec2 mx = pts.front();
		for (const auto& p : pts) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
		const glm::vec2 span = mx - mn;
		const bool horiz = span.x >= span.y;
		const glm::vec2 a =
			horiz ? glm::vec2{mn.x, 0.5f * (mn.y + mx.y)} : glm::vec2{0.5f * (mn.x + mx.x), mn.y};
		const glm::vec2 b =
			horiz ? glm::vec2{mx.x, 0.5f * (mn.y + mx.y)} : glm::vec2{0.5f * (mn.x + mx.x), mx.y};
		mark.kind = ShapeKind::Line;
		mark.stroked = 1;
		mark.evenOdd = 0;
		mark.rectMin = a;
		mark.rectMax = b;
		mark.center = 0.5f * (a + b);
		mark.strokeWidth = std::max(0.5f, horiz ? span.y : span.x);
		mark.path = detail::linePathMm(a, b);
	} else if (kind == ShapeKind::Polygon) {
		glm::vec2 c;
		float r = 0.f;
		if (!detail::fitCircleLoop(pts, c, r)) {
			return false;
		}
		const int n = mark.sides >= 3 ? mark.sides : 3;
		mark.kind = ShapeKind::Polygon;
		if (mark.family == PolyFamily::Regular && n == 3) {
			mark.family = PolyFamily::Triangle;
		}
		mark.sides = n;
		mark.center = c;
		mark.radius = r;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = detail::regularPolyPathMm(c, r, n, mark.rotation);
	} else if (kind == ShapeKind::Star) {
		glm::vec2 c;
		float r = 0.f;
		if (!detail::fitCircleLoop(pts, c, r)) {
			return false;
		}
		mark.kind = ShapeKind::Star;
		mark.center = c;
		mark.radius = r;
		mark.radius2 = mark.radius2 > 0.f ? mark.radius2 : r * 0.45f;
		mark.sides = mark.sides >= 3 ? mark.sides : 5;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = detail::starPathMm(c, mark.radius, mark.radius2, mark.sides, mark.rotation);
	} else if (kind == ShapeKind::Arc) {
		glm::vec2 c;
		float r = 0.f;
		if (!detail::fitCircleLoop(pts, c, r)) {
			return false;
		}
		mark.kind = ShapeKind::Arc;
		mark.center = c;
		mark.radius = r;
		mark.radius2 = r;
		if (std::abs(mark.endDeg - mark.startDeg) < 1.f) {
			mark.startDeg = 0.f;
			mark.endDeg = 180.f;
		}
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = detail::arcPathMm(c, r, r, mark.startDeg, mark.endDeg, mark.pie != 0);
	} else if (kind == ShapeKind::Ring) {
		if (contours.size() < 2) {
			return false;
		}
		if (detail::applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			detail::reassignZ(stack);
			return true;
		}
		glm::vec2 c;
		glm::vec2 ch;
		float R = 0.f;
		float r = 0.f;
		if (!detail::fitCircleLoop(contours[0], c, R) ||
			!detail::fitCircleLoop(contours[1], ch, r) || R <= r) {
			return false;
		}
		mark.kind = ShapeKind::Ring;
		mark.center = c;
		mark.radius = R;
		mark.radius2 = r;
		mark.stroked = 0;
		mark.evenOdd = 1;
		mark.path = detail::ringPathMm(c, R, r);
	} else if (kind == ShapeKind::Capsule) {
		float ang = 0.f;
		glm::vec2 mn;
		glm::vec2 mx;
		if (!detail::minObb(pts, ang, mn, mx)) {
			return false;
		}
		const float w = mx.x - mn.x;
		const float h = mx.y - mn.y;
		if (w < 1e-3f || h < 1e-3f) {
			return false;
		}
		const float cx = 0.5f * (mn.x + mx.x);
		const float cy = 0.5f * (mn.y + mx.y);
		const float ics = std::cos(ang);
		const float isn = std::sin(ang);
		const glm::vec2 mid{cx * ics - cy * isn, cx * isn + cy * ics};
		const float longHalf = 0.5f * std::max(w, h);
		const float rad = 0.5f * std::min(w, h);
		const float along = std::max(0.f, longHalf - rad);
		const float axis = (w >= h) ? ang : ang + glm::radians(90.f);
		mark.kind = ShapeKind::Capsule;
		mark.center = mid;
		mark.radius = rad;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = detail::stadiumPathMm(mid, along, rad, axis);
	} else if (kind == ShapeKind::Stroke) {
		if (contours.size() >= 2 && detail::applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			detail::reassignZ(stack);
			return true;
		}
		mark.kind = ShapeKind::Stroke;
		mark.stroked = 1;
		if (mark.strokeWidth <= 0.f) {
			const float area = contours.empty() ? 0.f : detail::shoelace(contours.front());
			const float peri = contours.empty() ? 0.f : detail::perimeter(contours.front());
			mark.strokeWidth = peri > 1.f ? std::max(0.5f, 2.f * area / peri) : 1.f;
		}
	} else {
		mark.kind = ShapeKind::Path;
		mark.stroked = 0;
		if (!detail::potraceExistingShape(mark) && !contours.empty()) {
			bool hasCubic = false;
			for (const auto& cmd : mark.path.commands) {
				if (cmd.type == ecs::CPath::Cmd::CubicTo) {
					hasCubic = true;
					break;
				}
			}
			if (!hasCubic) {
				ecs::CPath fitted = pathEdit::fitRingsToPath(contours, 0.8f);
				if (!fitted.empty()) {
					mark.path = std::move(fitted);
				}
			}
		}
	}
	ink.locked = true;
	retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
	detail::reassignZ(stack);
	return true;
}

bool setShapeCornerRadius(TraceStack& stack, int plate, int shape, float radius,
						  float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	if (mark.kind != ShapeKind::Rect) {
		return applyShapeKind(stack, plate, shape, ShapeKind::Rect, radius, false, contactTolMm);
	}
	const glm::vec2 mn = glm::min(mark.rectMin, mark.rectMax);
	const glm::vec2 mx = glm::max(mark.rectMin, mark.rectMax);
	mark.cornerRadius = std::clamp(radius, 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
	mark.path = detail::roundRectPathMm(mn, mx, mark.cornerRadius);
	ink.locked = true;
	retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
	return true;
}

bool expandShape(TraceStack& stack, int plate, int shape, float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	if (mark.kind == ShapeKind::Line) {
		glm::vec2 a = mark.rectMin;
		glm::vec2 b = mark.rectMax;
		if (glm::length(b - a) < 1e-4f) {
			a = {mark.center.x - 0.5f, mark.center.y};
			b = {mark.center.x + 0.5f, mark.center.y};
		}
		const glm::vec2 ab = b - a;
		glm::vec2 tang = glm::dot(ab, ab) > 1e-8f ? glm::normalize(ab) : glm::vec2{1.f, 0.f};
		const glm::vec2 n{-tang.y, tang.x};
		const float half = std::max(0.25f, mark.strokeWidth * 0.5f);
		const glm::vec2 p0 = a + n * half;
		const glm::vec2 p1 = b + n * half;
		const glm::vec2 p2 = b - n * half;
		const glm::vec2 p3 = a - n * half;
		mark.kind = ShapeKind::Rect;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.cornerRadius = 0.f;
		mark.rectMin = glm::min(glm::min(p0, p1), glm::min(p2, p3));
		mark.rectMax = glm::max(glm::max(p0, p1), glm::max(p2, p3));
		mark.path = detail::polyPath({p0, p1, p2, p3});
		ink.locked = true;
		retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
		detail::reassignZ(stack);
		return true;
	}
	if (mark.kind == ShapeKind::Stroke) {
		ecs::CPath band = offsetBandPath(mark.path, std::max(0.25f, mark.strokeWidth * 0.5f));
		if (band.empty()) {
			return false;
		}
		mark.kind = ShapeKind::Path;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = std::move(band);
		ink.locked = true;
		retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
		detail::reassignZ(stack);
		return true;
	}
	return false;
}

} // namespace trace
} // namespace rigkit
