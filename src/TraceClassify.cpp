#include "TraceInternal.h"
#include "TraceSettings.h"

#include "PathFitOps.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

ecs::CPath circlePath(const glm::vec2& c, float r, const detail::Work& work) {
	using Cmd = ecs::CPath::Cmd;
	const float k = r * detail::kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, work.toMm(c.x + r, c.y), {}, {}});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x, c.y + r), work.toMm(c.x + r, c.y + k),
							 work.toMm(c.x + k, c.y + r)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x - r, c.y), work.toMm(c.x - k, c.y + r),
							 work.toMm(c.x - r, c.y + k)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x, c.y - r), work.toMm(c.x - r, c.y - k),
							 work.toMm(c.x - k, c.y - r)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x + r, c.y), work.toMm(c.x + k, c.y - r),
							 work.toMm(c.x + r, c.y - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

void appendLoopMm(ecs::CPath& path, const std::vector<glm::vec2>& loop, const detail::Work& work) {
	if (loop.size() < 3) {
		return;
	}
	using Cmd = ecs::CPath::Cmd;
	path.commands.push_back({Cmd::MoveTo, work.toMm(loop[0].x, loop[0].y), {}, {}});
	for (size_t i = 1; i < loop.size(); ++i) {
		if (glm::length(loop[i] - loop[i - 1]) < 1e-4f) {
			continue;
		}
		path.commands.push_back({Cmd::LineTo, work.toMm(loop[i].x, loop[i].y), {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
}

ecs::CPath stadiumPath(const glm::vec2& c, float halfAlong, float r, float ang,
					   const detail::Work& work) {
	const float cs = std::cos(ang);
	const float sn = std::sin(ang);
	auto rot = [&](float x, float y) {
		return work.toMm(c.x + x * cs - y * sn, c.y + x * sn + y * cs);
	};
	const float k = r * detail::kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, rot(halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::LineTo, rot(-halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(-halfAlong - r, 0.f), rot(-halfAlong, -r - k),
							 rot(-halfAlong - r - k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(-halfAlong, r), rot(-halfAlong - r, k), rot(-halfAlong, r + k)});
	path.commands.push_back({Cmd::LineTo, rot(halfAlong, r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(halfAlong + r, 0.f), rot(halfAlong, r + k),
							 rot(halfAlong + r + k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(halfAlong, -r), rot(halfAlong + r, -k), rot(halfAlong, -r - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

bool spansWork(const std::vector<glm::vec2>& loop, const detail::Work& work) {
	float minx = 1e12f, miny = 1e12f, maxx = -1e12f, maxy = -1e12f;
	for (const auto& p : loop) {
		minx = std::min(minx, p.x);
		miny = std::min(miny, p.y);
		maxx = std::max(maxx, p.x);
		maxy = std::max(maxy, p.y);
	}
	const float mx = 0.08f * static_cast<float>(std::max(1, work.w));
	const float my = 0.08f * static_cast<float>(std::max(1, work.h));
	return minx <= mx && miny <= my && maxx >= static_cast<float>(work.w) - mx &&
		   maxy >= static_cast<float>(work.h) - my;
}

float loopRoundness(const std::vector<glm::vec2>& pts) {
	const float area = detail::shoelace(pts);
	const float peri = detail::perimeter(pts);
	return (4.f * 3.14159265f * area) / (peri * peri + 1e-6f);
}

bool circleThrough3(const glm::vec2& a, const glm::vec2& b, const glm::vec2& d, glm::vec2& c,
					float& r) {
	const float det = 2.f * (a.x * (b.y - d.y) + b.x * (d.y - a.y) + d.x * (a.y - b.y));
	if (std::abs(det) < 1e-3f) {
		return false;
	}
	const float a2 = a.x * a.x + a.y * a.y;
	const float b2 = b.x * b.x + b.y * b.y;
	const float d2 = d.x * d.x + d.y * d.y;
	c.x = (a2 * (b.y - d.y) + b2 * (d.y - a.y) + d2 * (a.y - b.y)) / det;
	c.y = (a2 * (d.x - b.x) + b2 * (a.x - d.x) + d2 * (b.x - a.x)) / det;
	r = glm::length(c - a);
	return r > 1.5f;
}

float distToSeg(const glm::vec2& p, const glm::vec2& a, const glm::vec2& b) {
	const glm::vec2 ab = b - a;
	const float ab2 = glm::dot(ab, ab) + 1e-8f;
	const float t = std::clamp(glm::dot(p - a, ab) / ab2, 0.f, 1.f);
	return glm::length(p - (a + ab * t));
}

void sortRing(std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : pts) {
		c += p;
	}
	c /= static_cast<float>(pts.size());
	std::sort(pts.begin(), pts.end(), [&](const glm::vec2& a, const glm::vec2& b) {
		return std::atan2(a.y - c.y, a.x - c.x) < std::atan2(b.y - c.y, b.x - c.x);
	});
}

std::vector<glm::vec2> convexHull(const std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return pts;
	}
	std::vector<glm::vec2> p = pts;
	std::sort(p.begin(), p.end(), [](const glm::vec2& a, const glm::vec2& b) {
		return a.x < b.x || (a.x == b.x && a.y < b.y);
	});
	auto cross = [](const glm::vec2& o, const glm::vec2& a, const glm::vec2& b) {
		return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
	};
	std::vector<glm::vec2> lower;
	for (const auto& q : p) {
		while (lower.size() >= 2 && cross(lower[lower.size() - 2], lower.back(), q) <= 0.f) {
			lower.pop_back();
		}
		lower.push_back(q);
	}
	std::vector<glm::vec2> upper;
	for (int i = static_cast<int>(p.size()) - 1; i >= 0; --i) {
		const auto& q = p[static_cast<size_t>(i)];
		while (upper.size() >= 2 && cross(upper[upper.size() - 2], upper.back(), q) <= 0.f) {
			upper.pop_back();
		}
		upper.push_back(q);
	}
	lower.pop_back();
	upper.pop_back();
	lower.insert(lower.end(), upper.begin(), upper.end());
	return lower;
}

void reduceHull(std::vector<glm::vec2>& hull, int keep) {
	keep = std::max(3, keep);
	auto cross = [](const glm::vec2& o, const glm::vec2& a, const glm::vec2& b) {
		return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
	};
	const float area = std::abs(detail::shoelace(hull)) + 1e-6f;
	int guard = 0;
	while (static_cast<int>(hull.size()) > keep && guard++ < 16) {
		const int n = static_cast<int>(hull.size());
		int best = -1;
		float bestA = 1e12f;
		for (int i = 0; i < n; ++i) {
			const float a = std::abs(cross(hull[static_cast<size_t>((i + n - 1) % n)],
										   hull[static_cast<size_t>(i)],
										   hull[static_cast<size_t>((i + 1) % n)]));
			if (a < bestA) {
				bestA = a;
				best = i;
			}
		}
		if (best < 0 || bestA > 0.08f * area) {
			break;
		}
		hull.erase(hull.begin() + best);
	}
}

void keepRadialPeaks(std::vector<glm::vec2>& hull, int keep) {
	keep = std::max(3, keep);
	if (static_cast<int>(hull.size()) <= keep) {
		return;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : hull) {
		c += p;
	}
	c /= static_cast<float>(hull.size());
	std::vector<std::pair<float, glm::vec2>> ranked;
	ranked.reserve(hull.size());
	for (const auto& p : hull) {
		ranked.push_back({glm::length(p - c), p});
	}
	std::sort(ranked.begin(), ranked.end(),
			  [](const auto& a, const auto& b) { return a.first > b.first; });
	if (ranked[static_cast<size_t>(keep - 1)].first <=
		ranked[static_cast<size_t>(keep)].first * 1.08f) {
		return;
	}
	hull.clear();
	for (int i = 0; i < keep; ++i) {
		hull.push_back(ranked[static_cast<size_t>(i)].second);
	}
	sortRing(hull);
}

void collapseHull(std::vector<glm::vec2>& hull) {
	reduceHull(hull, 4);
	int guard = 0;
	bool changed = true;
	while (changed && hull.size() > 3 && guard++ < 16) {
		changed = false;
		const int n = static_cast<int>(hull.size());
		float maxS = 0.f;
		int shortI = 0;
		float shortL = 1e12f;
		for (int i = 0; i < n; ++i) {
			const float e =
				glm::length(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
			maxS = std::max(maxS, e);
			if (e < shortL) {
				shortL = e;
				shortI = i;
			}
		}
		if (maxS > 1e-4f && shortL < 0.18f * maxS) {
			const int nxt = (shortI + 1) % n;
			const glm::vec2 mid =
				0.5f * (hull[static_cast<size_t>(shortI)] + hull[static_cast<size_t>(nxt)]);
			hull[static_cast<size_t>(shortI)] = mid;
			hull.erase(hull.begin() + nxt);
			changed = true;
			continue;
		}
		int flatI = -1;
		float flatA = 0.f;
		for (int i = 0; i < n; ++i) {
			const glm::vec2 prev = hull[static_cast<size_t>((i + n - 1) % n)];
			const glm::vec2 cur = hull[static_cast<size_t>(i)];
			const glm::vec2 next = hull[static_cast<size_t>((i + 1) % n)];
			const glm::vec2 u = glm::normalize(prev - cur);
			const glm::vec2 v = glm::normalize(next - cur);
			const float deg = glm::degrees(std::acos(std::clamp(glm::dot(u, v), -1.f, 1.f)));
			if (deg > flatA) {
				flatA = deg;
				flatI = i;
			}
		}
		if (flatI >= 0 && flatA > 160.f) {
			hull.erase(hull.begin() + flatI);
			changed = true;
		}
	}
}

bool classifyCircle(const std::vector<glm::vec2>& loop, const TraceSettings& s,
					const detail::Work& work, TraceShape& shape) {
	const float area = detail::shoelace(loop);
	const float peri = detail::perimeter(loop);
	if (area < 4.f || peri < 8.f) {
		return false;
	}
	const float circ = (4.f * 3.14159265f * area) / (peri * peri);
	if (circ < s.circleRoundness) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	float r = 0.f;
	for (const auto& p : loop) {
		r += glm::length(p - c);
	}
	r /= static_cast<float>(loop.size());
	if (r < 1.5f) {
		return false;
	}
	shape.kind = ShapeKind::Ellipse;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = r * (work.drawW / static_cast<float>(std::max(1, work.w)));
	shape.radius2 = shape.radius;
	shape.path = circlePath(c, r, work);
	return true;
}

bool classifyRect(const std::vector<glm::vec2>& loop, const TraceSettings& s,
				  const detail::Work& work, TraceShape& shape, bool allowCapsule) {
	float ang = 0.f;
	glm::vec2 mn{}, mx{};
	if (!detail::minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	const float box = w * h;
	if (w < 2.f || h < 2.f || box < 1.f) {
		return false;
	}
	const float fill = detail::shoelace(loop) / box;
	const float aspect = std::min(w, h) / std::max(w, h);
	const bool nibbleSquare = aspect >= 0.70f && fill >= 0.68f;
	if (fill < s.squareFill && !nibbleSquare && !(allowCapsule && fill >= 0.90f)) {
		return false;
	}
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	float useAng = ang;
	const float deg = std::fmod(std::abs(glm::degrees(ang)), 90.f);
	if (deg < s.axisSnapDeg || deg > 90.f - s.axisSnapDeg) {
		useAng = 0.f;
	}
	if (allowCapsule && aspect < 0.5f && fill >= 0.90f && aspect < s.squareAspect) {
		const float longHalf = 0.5f * std::max(w, h);
		const float rad = 0.5f * std::min(w, h);
		const float along = std::max(0.f, longHalf - rad);
		const float axis = (w >= h) ? useAng : useAng + glm::radians(90.f);
		const float ics = std::cos(useAng);
		const float isn = std::sin(useAng);
		const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
		shape.kind = ShapeKind::Capsule;
		shape.center = work.toMm(pix.x, pix.y);
		shape.radius = rad * (work.drawW / static_cast<float>(std::max(1, work.w)));
		shape.path = stadiumPath(pix, along, rad, axis, work);
		return true;
	}
	if (fill < s.squareFill && !nibbleSquare) {
		return false;
	}
	float rw = w;
	float rh = h;
	if (aspect >= s.squareAspect) {
		const float side = 0.5f * (w + h);
		rw = side;
		rh = side;
	}
	const float cs = std::cos(-useAng);
	const float sn = std::sin(-useAng);
	const glm::vec2 local[4] = {{-rw * 0.5f, -rh * 0.5f},
								{rw * 0.5f, -rh * 0.5f},
								{rw * 0.5f, rh * 0.5f},
								{-rw * 0.5f, rh * 0.5f}};
	std::vector<glm::vec2> mm;
	mm.reserve(4);
	for (const auto& q : local) {
		const float rx = q.x + cx;
		const float ry = q.y + cy;
		mm.push_back(work.toMm(rx * cs - ry * sn, rx * sn + ry * cs));
	}
	shape.kind = ShapeKind::Rect;
	shape.rectMin = mm[0];
	shape.rectMax = mm[2];
	shape.path = detail::polyPath(mm);
	return true;
}

bool classifyRoundRect(const std::vector<glm::vec2>& loop, const TraceSettings& s,
					   const detail::Work& work, TraceShape& shape) {
	if (loop.size() < 6) {
		return false;
	}
	glm::vec2 mn = loop.front();
	glm::vec2 mx = loop.front();
	for (const auto& p : loop) {
		mn = glm::min(mn, p);
		mx = glm::max(mx, p);
	}
	const float bw = mx.x - mn.x;
	const float bh = mx.y - mn.y;
	if (bw < 4.f || bh < 4.f) {
		return false;
	}
	const float box = bw * bh;
	const float fill = detail::shoelace(loop) / box;
	if (fill < s.squareFill * 0.92f) {
		return false;
	}
	const float rPx = detail::estimateCornerRadius(loop, mn, mx, nullptr);
	const float minSide = std::min(bw, bh);
	if (rPx < 0.08f * minSide || rPx > 0.49f * minSide) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	const glm::vec2 mmn = work.toMm(mn.x, mn.y);
	const glm::vec2 mmx = work.toMm(mx.x, mx.y);
	shape.kind = ShapeKind::Rect;
	shape.rectMin = glm::min(mmn, mmx);
	shape.rectMax = glm::max(mmn, mmx);
	shape.cornerRadius = rPx * scale;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = detail::roundRectPathMm(shape.rectMin, shape.rectMax, shape.cornerRadius);
	return true;
}

bool classifyLine(const std::vector<glm::vec2>& loop, const TraceSettings& s,
				  const detail::Work& work, TraceShape& shape) {
	if (loop.size() < 4 || spansWork(loop, work)) {
		return false;
	}
	if (loopRoundness(loop) >= 0.86f) {
		return false;
	}
	float ang = 0.f;
	glm::vec2 mn{};
	glm::vec2 mx{};
	if (!detail::minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	const float box = w * h;
	if (w < 2.f || h < 2.f || box < 1.f) {
		return false;
	}
	if (detail::shoelace(loop) / box < s.squareFill) {
		return false;
	}
	float useAng = ang;
	const float deg = std::fmod(std::abs(glm::degrees(ang)), 90.f);
	if (deg < s.axisSnapDeg || deg > 90.f - s.axisSnapDeg) {
		useAng = 0.f;
	}
	const float longW = std::max(w, h);
	const float shortW = std::min(w, h);
	const float axis = (w >= h) ? useAng : useAng + glm::radians(90.f);
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	const float ics = std::cos(useAng);
	const float isn = std::sin(useAng);
	const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
	const float half = 0.5f * longW;
	const glm::vec2 dir{std::cos(axis), std::sin(axis)};
	const glm::vec2 a = pix - dir * half;
	const glm::vec2 b = pix + dir * half;
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Line;
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.strokeWidth = shortW * scale;
	shape.rectMin = work.toMm(a.x, a.y);
	shape.rectMax = work.toMm(b.x, b.y);
	shape.center = 0.5f * (shape.rectMin + shape.rectMax);
	shape.rotation = glm::degrees(axis);
	shape.path = detail::linePathMm(shape.rectMin, shape.rectMax);
	return true;
}

bool classifyEllipse(const std::vector<glm::vec2>& loop, const TraceSettings& s,
					 const detail::Work& work, TraceShape& shape) {
	if (loop.size() < 6 || spansWork(loop, work)) {
		return false;
	}
	float ang = 0.f;
	glm::vec2 mn{};
	glm::vec2 mx{};
	if (!detail::minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	if (w < 4.f || h < 4.f) {
		return false;
	}
	const float rx = 0.5f * w;
	const float ry = 0.5f * h;
	const float aspect = std::min(rx, ry) / std::max(rx, ry);
	const float circ = loopRoundness(loop);
	if (aspect > 0.88f) {
		return classifyCircle(loop, s, work, shape);
	}
	if (circ < 0.55f) {
		return false;
	}
	const float fill = detail::shoelace(loop) / (w * h);
	if (fill < 0.68f || fill > 0.90f) {
		return false;
	}
	{
		const auto hull = convexHull(loop);
		float maxE = 0.f;
		for (size_t i = 0; i < hull.size(); ++i) {
			maxE = std::max(maxE, glm::length(hull[(i + 1) % hull.size()] - hull[i]));
		}
		if (maxE > 0.55f * std::max(w, h)) {
			return false;
		}
	}
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	const float ics = std::cos(ang);
	const float isn = std::sin(ang);
	const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Ellipse;
	shape.center = work.toMm(pix.x, pix.y);
	shape.radius = rx * scale;
	shape.radius2 = ry * scale;
	shape.rotation = glm::degrees(ang);
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = detail::ellipsePathMm(shape.center, shape.radius, shape.radius2);
	return true;
}

bool classifyArc(const std::vector<glm::vec2>& loop, const TraceSettings& s,
				 const detail::Work& work, TraceShape& shape) {
	if (loop.size() < 6 || spansWork(loop, work)) {
		return false;
	}
	std::vector<glm::vec2> hull = convexHull(loop);
	if (hull.size() < 4) {
		return false;
	}
	sortRing(hull);
	const int n = static_cast<int>(hull.size());
	int li = 0;
	float llen = 0.f;
	for (int i = 0; i < n; ++i) {
		const float e =
			glm::length(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
		if (e > llen) {
			llen = e;
			li = i;
		}
	}
	const glm::vec2 a = hull[static_cast<size_t>(li)];
	const glm::vec2 b = hull[static_cast<size_t>((li + 1) % n)];
	if (llen < 4.f) {
		return false;
	}
	glm::vec2 far = a;
	float farD = 0.f;
	for (int i = 0; i < n; ++i) {
		if (i == li || i == (li + 1) % n) {
			continue;
		}
		const float d = distToSeg(hull[static_cast<size_t>(i)], a, b);
		if (d > farD) {
			farD = d;
			far = hull[static_cast<size_t>(i)];
		}
	}
	if (farD < 2.5f) {
		return false;
	}
	glm::vec2 c;
	float r = 0.f;
	if (!circleThrough3(a, b, far, c, r)) {
		return false;
	}
	int onCircle = 0;
	int onChord = 0;
	int bad = 0;
	const float circTol = std::max(1.8f, 0.14f * r);
	const float chordTol = std::max(1.8f, 0.10f * r);
	for (const auto& p : loop) {
		const float dc = std::abs(glm::length(p - c) - r);
		const float ds = distToSeg(p, a, b);
		if (ds < chordTol && ds <= dc) {
			++onChord;
		} else if (dc < circTol) {
			++onCircle;
		} else {
			++bad;
		}
	}
	if (onCircle < static_cast<int>(loop.size()) / 3) {
		return false;
	}
	if (bad > static_cast<int>(loop.size()) / 5) {
		return false;
	}
	const float angA = std::atan2(a.y - c.y, a.x - c.x);
	const float angB = std::atan2(b.y - c.y, b.x - c.x);
	const float angF = std::atan2(far.y - c.y, far.x - c.x);
	auto sweepContains = [](float start, float sweep, float q) {
		float t = q - start;
		while (t < 0.f) {
			t += 6.2831853f;
		}
		while (t >= 6.2831853f) {
			t -= 6.2831853f;
		}
		return t <= sweep + 0.02f;
	};
	float start = angA;
	float sweep = angB - angA;
	while (sweep < 0.f) {
		sweep += 6.2831853f;
	}
	if (!sweepContains(start, sweep, angF)) {
		start = angB;
		sweep = 6.2831853f - sweep;
	}
	const float spanDeg = glm::degrees(sweep);
	if (spanDeg < 80.f || spanDeg > 270.f) {
		return false;
	}
	const bool pie = onChord > static_cast<int>(loop.size()) / 12;
	(void)s;
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Arc;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = r * scale;
	shape.radius2 = shape.radius;
	shape.startDeg = glm::degrees(start);
	shape.endDeg = shape.startDeg + spanDeg;
	shape.pie = pie ? 1 : 0;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = detail::arcPathMm(shape.center, shape.radius, shape.radius2, shape.startDeg,
								   shape.endDeg, pie);
	return true;
}

bool classifyRing(const std::vector<glm::vec2>& outer, const std::vector<glm::vec2>& hole,
				  const detail::Work& work, TraceShape& shape) {
	glm::vec2 c;
	glm::vec2 ch;
	float R = 0.f;
	float r = 0.f;
	if (!detail::fitCircleLoop(outer, c, R) || !detail::fitCircleLoop(hole, ch, r) || R <= r) {
		return false;
	}
	if (glm::length(c - ch) > 0.22f * R) {
		return false;
	}
	if (loopRoundness(outer) < 0.62f || loopRoundness(hole) < 0.50f) {
		return false;
	}
	if ((R - r) <= 0.5f * R) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Ring;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = R * scale;
	shape.radius2 = r * scale;
	shape.stroked = 0;
	shape.evenOdd = 1;
	shape.path = detail::ringPathMm(shape.center, shape.radius, shape.radius2);
	return true;
}

bool classifyStar(const std::vector<glm::vec2>& loop, const detail::Work& work, TraceShape& shape) {
	if (loop.size() < 10 || spansWork(loop, work)) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	std::vector<float> rads;
	std::vector<float> angs;
	rads.reserve(loop.size());
	float mean = 0.f;
	for (const auto& p : loop) {
		const glm::vec2 d = p - c;
		const float len = glm::length(d);
		rads.push_back(len);
		angs.push_back(std::atan2(d.y, d.x));
		mean += len;
	}
	mean /= static_cast<float>(loop.size());
	int peaks = 0;
	float outer = 0.f;
	float inner = mean;
	for (size_t i = 0; i < rads.size(); ++i) {
		const float prev = rads[(i + rads.size() - 1) % rads.size()];
		const float next = rads[(i + 1) % rads.size()];
		if (rads[i] > prev && rads[i] >= next && rads[i] > mean * 1.12f) {
			++peaks;
			outer = std::max(outer, rads[i]);
		}
		if (rads[i] < prev && rads[i] <= next && rads[i] < mean * 0.92f) {
			inner = std::min(inner, rads[i]);
		}
	}
	if (peaks < 4 || peaks > 12 || outer < mean * 1.15f || inner > mean * 0.9f) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Star;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = outer * scale;
	shape.radius2 = inner * scale;
	shape.sides = peaks;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = detail::starPathMm(shape.center, shape.radius, shape.radius2, peaks, 0.f);
	return true;
}

bool classifyRegular(const std::vector<glm::vec2>& loop, const detail::Work& work,
					 TraceShape& shape) {
	if (loop.size() < 5 || spansWork(loop, work)) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	float meanR = 0.f;
	for (const auto& p : loop) {
		meanR += glm::length(p - c);
	}
	meanR /= static_cast<float>(loop.size());
	if (meanR < 3.f) {
		return false;
	}
	const int tries[] = {3, 5, 6, 8, 10};
	int bestN = 0;
	float bestErr = 1e12f;
	float bestRot = 0.f;
	for (int n : tries) {
		for (int k = 0; k < n; ++k) {
			const float rot = static_cast<float>(k) * 6.2831853f / static_cast<float>(n * 4);
			float err = 0.f;
			for (const auto& p : loop) {
				const float a = std::atan2(p.y - c.y, p.x - c.x) - rot;
				const float step = 6.2831853f / static_cast<float>(n);
				const float snapped = std::round(a / step) * step + rot;
				const glm::vec2 q{c.x + meanR * std::cos(snapped), c.y + meanR * std::sin(snapped)};
				err += glm::length(p - q);
			}
			err /= static_cast<float>(loop.size());
			if (err < bestErr) {
				bestErr = err;
				bestN = n;
				bestRot = rot;
			}
		}
	}
	if (bestN < 3 || bestErr > 0.16f * meanR) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Polygon;
	shape.family = (bestN == 3) ? PolyFamily::Triangle : PolyFamily::Regular;
	shape.sides = bestN;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = meanR * scale;
	shape.rotation = glm::degrees(bestRot);
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = detail::regularPolyPathMm(shape.center, shape.radius, bestN, shape.rotation);
	return true;
}

bool classifyPolyFamily(const std::vector<glm::vec2>& loop, const detail::Work& work,
						TraceShape& shape) {
	if (loop.size() < 3 || spansWork(loop, work)) {
		return false;
	}
	std::vector<glm::vec2> hull = convexHull(loop);
	if (hull.size() < 3 || hull.size() > 6) {
		std::vector<glm::vec2> simp = loop;
		detail::simplify(simp, std::max(1.6f, 0.08f * detail::perimeter(loop) /
												  static_cast<float>(loop.size())));
		hull = convexHull(simp);
	}
	collapseHull(hull);
	keepRadialPeaks(hull, 4);
	if (hull.size() > 4 && hull.size() <= 16) {
		glm::vec2 pMinSum = hull.front();
		glm::vec2 pMaxSum = hull.front();
		glm::vec2 pMinDif = hull.front();
		glm::vec2 pMaxDif = hull.front();
		for (const auto& p : hull) {
			if (p.x + p.y < pMinSum.x + pMinSum.y) {
				pMinSum = p;
			}
			if (p.x + p.y > pMaxSum.x + pMaxSum.y) {
				pMaxSum = p;
			}
			if (p.x - p.y < pMinDif.x - pMinDif.y) {
				pMinDif = p;
			}
			if (p.x - p.y > pMaxDif.x - pMaxDif.y) {
				pMaxDif = p;
			}
		}
		std::vector<glm::vec2> ext{pMinSum, pMaxDif, pMaxSum, pMinDif};
		sortRing(ext);
		std::vector<glm::vec2> uniq;
		for (const auto& p : ext) {
			if (uniq.empty() || glm::length(p - uniq.back()) > 1.2f) {
				uniq.push_back(p);
			}
		}
		if (uniq.size() >= 3 && glm::length(uniq.front() - uniq.back()) <= 1.2f) {
			uniq.pop_back();
		}
		if (uniq.size() == 3 || uniq.size() == 4) {
			hull = std::move(uniq);
		}
	}
	if (hull.size() < 3 || hull.size() > 4) {
		return false;
	}
	sortRing(hull);
	auto side = [&](int i) {
		return glm::length(hull[static_cast<size_t>((i + 1) % static_cast<int>(hull.size()))] -
						   hull[static_cast<size_t>(i)]);
	};
	auto ang = [&](int i) {
		const int n = static_cast<int>(hull.size());
		const glm::vec2 a = glm::normalize(hull[static_cast<size_t>((i + n - 1) % n)] -
										   hull[static_cast<size_t>(i)]);
		const glm::vec2 b =
			glm::normalize(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
		return glm::degrees(std::acos(std::clamp(glm::dot(a, b), -1.f, 1.f)));
	};
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : hull) {
		c += p;
	}
	c /= static_cast<float>(hull.size());
	shape.kind = ShapeKind::Polygon;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.center = work.toMm(c.x, c.y);
	shape.sides = static_cast<int>(hull.size());
	if (hull.size() == 3) {
		bool right = false;
		for (int i = 0; i < 3; ++i) {
			if (std::abs(ang(i) - 90.f) < 12.f) {
				right = true;
			}
		}
		shape.family = right ? PolyFamily::RightTriangle : PolyFamily::Triangle;
		std::vector<glm::vec2> mm = detail::loopToMm(hull, work);
		shape.path = detail::polyPath(mm);
		return true;
	}
	const float s0 = side(0);
	const float s1 = side(1);
	const float s2 = side(2);
	const float s3 = side(3);
	const float mean = 0.25f * (s0 + s1 + s2 + s3);
	const bool eq = std::abs(s0 - mean) / mean < 0.12f && std::abs(s1 - mean) / mean < 0.12f &&
					std::abs(s2 - mean) / mean < 0.12f && std::abs(s3 - mean) / mean < 0.12f;
	auto parallel = [&](int i, int j) {
		const int n = 4;
		const glm::vec2 a = hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)];
		const glm::vec2 b = hull[static_cast<size_t>((j + 1) % n)] - hull[static_cast<size_t>(j)];
		return std::abs(a.x * b.y - a.y * b.x) < 0.18f * (glm::length(a) * glm::length(b) + 1e-4f);
	};
	const bool adjEq = (std::abs(s0 - s1) / mean < 0.12f && std::abs(s2 - s3) / mean < 0.12f) ||
					   (std::abs(s1 - s2) / mean < 0.12f && std::abs(s3 - s0) / mean < 0.12f);
	if (eq && parallel(0, 2) && parallel(1, 3)) {
		shape.family = PolyFamily::Rhombus;
	} else if (adjEq) {
		shape.family = PolyFamily::Kite;
	} else if (parallel(0, 2) && parallel(1, 3)) {
		shape.family = PolyFamily::Parallelogram;
	} else if (parallel(0, 2) || parallel(1, 3)) {
		shape.family = PolyFamily::Trapezium;
	} else {
		shape.family = eq ? PolyFamily::Rhombus : PolyFamily::Kite;
	}
	(void)scale;
	shape.path = detail::polyPath(detail::loopToMm(hull, work));
	return true;
}

void classifyIsland(const std::vector<uint8_t>& fg, const std::vector<glm::vec2>& outer,
					const std::vector<std::vector<glm::vec2>>& holes, const TraceSettings& s,
					const detail::Work& work, TraceShape& shape, int fillStyle) {
	if (holes.size() == 1) {
		if (detail::applyCircularStrokeMm(shape, detail::loopToMm(outer, work),
										  detail::loopToMm(holes.front(), work))) {
			return;
		}
		if (classifyRing(outer, holes.front(), work, shape)) {
			return;
		}
		const float holeFrac = detail::shoelace(holes.front()) / (detail::shoelace(outer) + 1e-6f);
		if (holeFrac > 0.45f &&
			detail::tryStroke(fg, outer, work.w, work.h, s, work, shape, &holes.front())) {
			return;
		}
	}
	std::vector<std::vector<glm::vec2>> useHoles = holes;
	if (fillStyle >= 0) {
		const bool ringHole =
			holes.size() == 1 && detail::shoelace(holes.front()) > 0.12f * detail::shoelace(outer);
		if (!ringHole) {
			useHoles.clear();
		}
	}
	if (useHoles.empty() && classifyLine(outer, s, work, shape)) {
		return;
	}
	const bool strokeFirst = s.preferStroke;
	if (useHoles.empty() && strokeFirst &&
		detail::tryStroke(fg, outer, work.w, work.h, s, work, shape, nullptr)) {
		return;
	}
	if (useHoles.empty() && classifyEllipse(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && !spansWork(outer, work) && classifyRoundRect(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && !spansWork(outer, work) && classifyRect(outer, s, work, shape, true)) {
		return;
	}
	if (useHoles.empty() && !strokeFirst &&
		detail::tryStroke(fg, outer, work.w, work.h, s, work, shape, nullptr)) {
		return;
	}
	if (useHoles.empty() && classifyArc(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyStar(outer, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyRegular(outer, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyPolyFamily(outer, work, shape)) {
		return;
	}

	std::vector<uint8_t> island(fg.size(), 0);
	if (work.w > 0 && work.h > 0 && fg.size() >= static_cast<size_t>(work.w * work.h)) {
		int seed = -1;
		const glm::vec2 c = detail::contourCentroid(outer);
		const int cx = std::clamp(static_cast<int>(c.x), 0, work.w - 1);
		const int cy = std::clamp(static_cast<int>(c.y), 0, work.h - 1);
		const int cIdx = cy * work.w + cx;
		if (fg[static_cast<size_t>(cIdx)] != 0 &&
			detail::pointInPoly({static_cast<float>(cx) + 0.5f, static_cast<float>(cy) + 0.5f},
								outer)) {
			seed = cIdx;
		}
		if (seed < 0) {
			for (int y = 0; y < work.h && seed < 0; ++y) {
				for (int x = 0; x < work.w && seed < 0; ++x) {
					const size_t i = static_cast<size_t>(y * work.w + x);
					if (fg[i] == 0) {
						continue;
					}
					const glm::vec2 q{static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f};
					if (detail::pointInPoly(q, outer)) {
						bool inHole = false;
						for (const auto& hole : useHoles) {
							if (detail::pointInPoly(q, hole)) {
								inHole = true;
								break;
							}
						}
						if (!inHole) {
							seed = static_cast<int>(i);
						}
					}
				}
			}
		}
		if (seed >= 0) {
			std::vector<int> st;
			st.push_back(seed);
			island[static_cast<size_t>(seed)] = 1;
			while (!st.empty()) {
				const int cur = st.back();
				st.pop_back();
				const int x = cur % work.w;
				const int y = cur / work.w;
				const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < work.w ? cur + 1 : -1,
								   y > 0 ? cur - work.w : -1, y + 1 < work.h ? cur + work.h : -1};
				for (int k : nb) {
					if (k < 0 || fg[static_cast<size_t>(k)] == 0 ||
						island[static_cast<size_t>(k)] != 0) {
						continue;
					}
					island[static_cast<size_t>(k)] = 1;
					st.push_back(k);
				}
			}
		}
	}
	if (detail::potraceFgToShape(island, s, work, shape)) {
		return;
	}
	std::vector<std::vector<glm::vec2>> ringsMm;
	ringsMm.push_back(detail::loopToMm(outer, work));
	for (const auto& hole : useHoles) {
		ringsMm.push_back(detail::loopToMm(hole, work));
	}
	shape.kind = ShapeKind::Path;
	shape.path = pathEdit::fitRingsToPath(ringsMm, std::max(0.35f, s.fitError));
	if (shape.path.empty()) {
		appendLoopMm(shape.path, outer, work);
		for (const auto& hole : useHoles) {
			appendLoopMm(shape.path, hole, work);
		}
	}
	if (!useHoles.empty()) {
		shape.evenOdd = 1;
	}
}

} // namespace

namespace detail {

ecs::CPath polyPath(const std::vector<glm::vec2>& mm) {
	ecs::CPath path;
	if (mm.size() < 3) {
		return path;
	}
	using Cmd = ecs::CPath::Cmd;
	path.commands.push_back({Cmd::MoveTo, mm.front(), {}, {}});
	for (size_t i = 1; i < mm.size(); ++i) {
		if (glm::length(mm[i] - mm[i - 1]) < 1e-4f) {
			continue;
		}
		path.commands.push_back({Cmd::LineTo, mm[i], {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

std::vector<glm::vec2> loopToMm(const std::vector<glm::vec2>& loop, const Work& work) {
	std::vector<glm::vec2> mm;
	mm.reserve(loop.size());
	for (const auto& p : loop) {
		mm.push_back(work.toMm(p.x, p.y));
	}
	return mm;
}

ecs::CPath linePathMm(const glm::vec2& a, const glm::vec2& b) {
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, a, {}, {}});
	path.commands.push_back({Cmd::LineTo, b, {}, {}});
	return path;
}

ecs::CPath ellipsePathMm(const glm::vec2& c, float rx, float ry) {
	using Cmd = ecs::CPath::Cmd;
	const float kx = rx * kCircleK;
	const float ky = ry * kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {c.x + rx, c.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x, c.y + ry}, {c.x + rx, c.y + ky}, {c.x + kx, c.y + ry}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x - rx, c.y}, {c.x - kx, c.y + ry}, {c.x - rx, c.y + ky}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x, c.y - ry}, {c.x - rx, c.y - ky}, {c.x - kx, c.y - ry}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x + rx, c.y}, {c.x + kx, c.y - ry}, {c.x + rx, c.y - ky}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath regularPolyPathMm(const glm::vec2& c, float r, int sides, float rotDeg) {
	sides = std::max(3, sides);
	const float rot = glm::radians(rotDeg);
	std::vector<glm::vec2> pts;
	pts.reserve(static_cast<size_t>(sides));
	for (int i = 0; i < sides; ++i) {
		const float a = rot + static_cast<float>(i) * 6.2831853f / static_cast<float>(sides);
		pts.push_back({c.x + r * std::cos(a), c.y + r * std::sin(a)});
	}
	return polyPath(pts);
}

ecs::CPath starPathMm(const glm::vec2& c, float outer, float inner, int points, float rotDeg) {
	points = std::max(3, points);
	const float rot = glm::radians(rotDeg);
	std::vector<glm::vec2> pts;
	pts.reserve(static_cast<size_t>(points * 2));
	for (int i = 0; i < points; ++i) {
		const float a0 = rot + static_cast<float>(i) * 6.2831853f / static_cast<float>(points);
		const float a1 = a0 + 3.14159265f / static_cast<float>(points);
		pts.push_back({c.x + outer * std::cos(a0), c.y + outer * std::sin(a0)});
		pts.push_back({c.x + inner * std::cos(a1), c.y + inner * std::sin(a1)});
	}
	return polyPath(pts);
}

ecs::CPath ringPathMm(const glm::vec2& c, float outer, float inner) {
	ecs::CPath path = ellipsePathMm(c, outer, outer);
	const ecs::CPath hole = ellipsePathMm(c, inner, inner);
	path.commands.insert(path.commands.end(), hole.commands.begin(), hole.commands.end());
	return path;
}

ecs::CPath arcPathMm(const glm::vec2& c, float rx, float ry, float startDeg, float endDeg,
					 bool pie) {
	float sweep = endDeg - startDeg;
	while (sweep <= 0.f) {
		sweep += 360.f;
	}
	if (sweep > 359.f) {
		return ellipsePathMm(c, rx, ry);
	}
	const int segs = std::max(1, static_cast<int>(std::ceil(sweep / 90.f)));
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	auto pt = [&](float deg) {
		const float a = glm::radians(deg);
		return glm::vec2{c.x + rx * std::cos(a), c.y + ry * std::sin(a)};
	};
	path.commands.push_back({Cmd::MoveTo, pt(startDeg), {}, {}});
	for (int i = 0; i < segs; ++i) {
		const float a0 = startDeg + sweep * static_cast<float>(i) / static_cast<float>(segs);
		const float a1 = startDeg + sweep * static_cast<float>(i + 1) / static_cast<float>(segs);
		const float mid = 0.5f * (a0 + a1);
		const glm::vec2 p1 = pt(a1);
		const float step = glm::radians(a1 - a0);
		const float k = (4.f / 3.f) * std::tan(step * 0.25f);
		const glm::vec2 t0{-rx * std::sin(glm::radians(a0)), ry * std::cos(glm::radians(a0))};
		const glm::vec2 t1{-rx * std::sin(glm::radians(a1)), ry * std::cos(glm::radians(a1))};
		(void)mid;
		path.commands.push_back({Cmd::CubicTo, p1, pt(a0) + t0 * k, p1 - t1 * k});
	}
	if (pie) {
		path.commands.push_back({Cmd::LineTo, c, {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath circlePathMm(const glm::vec2& c, float r) {
	using Cmd = ecs::CPath::Cmd;
	const float k = r * kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {c.x + r, c.y}, {}, {}});
	path.commands.push_back({Cmd::CubicTo, {c.x, c.y + r}, {c.x + r, c.y + k}, {c.x + k, c.y + r}});
	path.commands.push_back({Cmd::CubicTo, {c.x - r, c.y}, {c.x - k, c.y + r}, {c.x - r, c.y + k}});
	path.commands.push_back({Cmd::CubicTo, {c.x, c.y - r}, {c.x - r, c.y - k}, {c.x - k, c.y - r}});
	path.commands.push_back({Cmd::CubicTo, {c.x + r, c.y}, {c.x + k, c.y - r}, {c.x + r, c.y - k}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath stadiumPathMm(const glm::vec2& c, float halfAlong, float r, float ang) {
	const float cs = std::cos(ang);
	const float sn = std::sin(ang);
	auto rot = [&](float x, float y) {
		return glm::vec2{c.x + x * cs - y * sn, c.y + x * sn + y * cs};
	};
	const float k = r * kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, rot(halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::LineTo, rot(-halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(-halfAlong - r, 0.f), rot(-halfAlong, -r - k),
							 rot(-halfAlong - r - k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(-halfAlong, r), rot(-halfAlong - r, k), rot(-halfAlong, r + k)});
	path.commands.push_back({Cmd::LineTo, rot(halfAlong, r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(halfAlong + r, 0.f), rot(halfAlong, r + k),
							 rot(halfAlong + r + k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(halfAlong, -r), rot(halfAlong + r, -k), rot(halfAlong, -r - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath roundRectPathMm(const glm::vec2& mn, const glm::vec2& mx, float r) {
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	float rad = std::clamp(r, 0.f, 0.5f * std::min(w, h));
	if (rad < 1e-3f) {
		return polyPath({mn, {mx.x, mn.y}, mx, {mn.x, mx.y}});
	}
	const float k = rad * kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {mn.x + rad, mn.y}, {}, {}});
	path.commands.push_back({Cmd::LineTo, {mx.x - rad, mn.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mx.x, mn.y + rad}, {mx.x - rad + k, mn.y}, {mx.x, mn.y + rad - k}});
	path.commands.push_back({Cmd::LineTo, {mx.x, mx.y - rad}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mx.x - rad, mx.y}, {mx.x, mx.y - rad + k}, {mx.x - rad + k, mx.y}});
	path.commands.push_back({Cmd::LineTo, {mn.x + rad, mx.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mn.x, mx.y - rad}, {mn.x + rad - k, mx.y}, {mn.x, mx.y - rad + k}});
	path.commands.push_back({Cmd::LineTo, {mn.x, mn.y + rad}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mn.x + rad, mn.y}, {mn.x, mn.y + rad - k}, {mn.x + rad - k, mn.y}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

bool minObb(const std::vector<glm::vec2>& loop, float& ang, glm::vec2& mn, glm::vec2& mx) {
	if (loop.size() < 4) {
		return false;
	}
	float best = 1e12f;
	ang = 0.f;
	mn = {0.f, 0.f};
	mx = {0.f, 0.f};
	for (int a = 0; a < 90; a += 2) {
		const float rad = glm::radians(static_cast<float>(a));
		const float cs = std::cos(rad);
		const float sn = std::sin(rad);
		glm::vec2 tmn{1e12f, 1e12f};
		glm::vec2 tmx{-1e12f, -1e12f};
		for (const auto& p : loop) {
			const glm::vec2 q{p.x * cs + p.y * sn, -p.x * sn + p.y * cs};
			tmn = glm::min(tmn, q);
			tmx = glm::max(tmx, q);
		}
		const float area = (tmx.x - tmn.x) * (tmx.y - tmn.y);
		if (area > 0.f && area < best) {
			best = area;
			ang = rad;
			mn = tmn;
			mx = tmx;
		}
	}
	return best < 1e12f;
}

bool enclosingCircle(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r) {
	if (pts.size() < 3) {
		return false;
	}
	int ia = 0;
	int ib = 0;
	float best = 0.f;
	for (int i = 0; i < static_cast<int>(pts.size()); ++i) {
		for (int j = i + 1; j < static_cast<int>(pts.size()); ++j) {
			const float d = glm::length(pts[static_cast<size_t>(i)] - pts[static_cast<size_t>(j)]);
			if (d > best) {
				best = d;
				ia = i;
				ib = j;
			}
		}
	}
	c = 0.5f * (pts[static_cast<size_t>(ia)] + pts[static_cast<size_t>(ib)]);
	r = 0.5f * best;
	for (const auto& p : pts) {
		const float d = glm::length(p - c);
		if (d > r) {
			const float nr = 0.5f * (r + d);
			if (d > 1e-6f) {
				c += (p - c) * ((nr - r) / d);
			}
			r = nr;
		}
	}
	return r > 1e-3f;
}

bool fitCircleLoop(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r) {
	if (pts.size() < 3) {
		return false;
	}
	glm::vec2 mn = pts.front();
	glm::vec2 mx = pts.front();
	c = {0.f, 0.f};
	for (const auto& p : pts) {
		c += p;
		mn = glm::min(mn, p);
		mx = glm::max(mx, p);
	}
	c /= static_cast<float>(pts.size());
	float meanR = 0.f;
	for (const auto& p : pts) {
		meanR += glm::length(p - c);
	}
	meanR /= static_cast<float>(pts.size());
	const float inscribed = 0.5f * std::min(mx.x - mn.x, mx.y - mn.y);
	r = std::min(meanR, inscribed);
	return r > 1e-3f;
}

bool applyCircularStrokeMm(TraceShape& shape, const std::vector<glm::vec2>& outer,
						   const std::vector<glm::vec2>& hole) {
	glm::vec2 c;
	glm::vec2 ch;
	float R = 0.f;
	float r = 0.f;
	if (!fitCircleLoop(outer, c, R) || !fitCircleLoop(hole, ch, r) || R <= r) {
		return false;
	}
	if ((R - r) > 0.5f * R) {
		return false;
	}
	if (glm::length(c - ch) > 0.25f * R) {
		return false;
	}
	if (loopRoundness(outer) < 0.66f || loopRoundness(hole) < 0.55f) {
		return false;
	}
	shape.kind = ShapeKind::Stroke;
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.center = c;
	shape.radius = 0.5f * (R + r);
	shape.strokeWidth = std::max(0.35f, R - r);
	shape.path = circlePathMm(c, shape.radius);
	return true;
}

bool pointInRoundRect(const glm::vec2& q, const glm::vec2& mn, const glm::vec2& mx, float r) {
	if (q.x < mn.x || q.x > mx.x || q.y < mn.y || q.y > mx.y) {
		return false;
	}
	const float rad = std::max(0.f, r);
	if (rad <= 1e-4f) {
		return true;
	}
	if (q.x >= mn.x + rad && q.x <= mx.x - rad) {
		return true;
	}
	if (q.y >= mn.y + rad && q.y <= mx.y - rad) {
		return true;
	}
	glm::vec2 cc;
	if (q.x < mn.x + rad && q.y < mn.y + rad) {
		cc = {mn.x + rad, mn.y + rad};
	} else if (q.x > mx.x - rad && q.y < mn.y + rad) {
		cc = {mx.x - rad, mn.y + rad};
	} else if (q.x > mx.x - rad && q.y > mx.y - rad) {
		cc = {mx.x - rad, mx.y - rad};
	} else {
		cc = {mn.x + rad, mx.y - rad};
	}
	return glm::length(q - cc) <= rad + 1e-3f;
}

float estimateCornerRadius(const std::vector<glm::vec2>& pts, const glm::vec2& mn,
						   const glm::vec2& mx, const std::vector<glm::vec2>* skipCorners) {
	const glm::vec2 corners[4] = {mn, {mx.x, mn.y}, mx, {mn.x, mx.y}};
	const float inv = 1.f / (1.41421356f - 1.f);
	float acc = 0.f;
	int n = 0;
	for (const auto& corner : corners) {
		if (skipCorners) {
			bool skip = false;
			for (const auto& s : *skipCorners) {
				if (glm::length(s - corner) < 1e-3f) {
					skip = true;
					break;
				}
			}
			if (skip) {
				continue;
			}
		}
		float d = 1e12f;
		for (const auto& p : pts) {
			d = std::min(d, glm::length(p - corner));
		}
		if (d < 1e-4f || d > 0.5f * std::min(mx.x - mn.x, mx.y - mn.y)) {
			continue;
		}
		acc += d * inv;
		++n;
	}
	if (n < 1) {
		return 0.f;
	}
	return std::clamp(acc / static_cast<float>(n), 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
}

void squareBounds(glm::vec2& mn, glm::vec2& mx) {
	const glm::vec2 c = 0.5f * (mn + mx);
	const float side = 0.5f * std::max(mx.x - mn.x, mx.y - mn.y);
	mn = c - glm::vec2{side, side};
	mx = c + glm::vec2{side, side};
}

bool isPrimitive(const TraceShape& shape) {
	return shape.kind == ShapeKind::Rect || shape.kind == ShapeKind::Ellipse ||
		   shape.kind == ShapeKind::Polygon || shape.kind == ShapeKind::Star ||
		   shape.kind == ShapeKind::Arc || shape.kind == ShapeKind::Ring ||
		   shape.kind == ShapeKind::Capsule;
}

void finishPlate(const std::vector<uint8_t>& fg, std::vector<std::vector<glm::vec2>> loops,
				 const TraceSettings& s, const Work& work, TracePlate& plate) {
	std::vector<std::vector<glm::vec2>> kept;
	for (auto& loop : loops) {
		if (shoelace(loop) < s.despeckleArea) {
			continue;
		}
		simplify(loop, std::max(0.35f, s.simplifyTolerance * 0.5f));
		if (loop.size() >= 3) {
			kept.push_back(std::move(loop));
		}
	}
	if (kept.empty()) {
		return;
	}
	std::sort(kept.begin(), kept.end(),
			  [](const auto& a, const auto& b) { return shoelace(a) > shoelace(b); });

	std::vector<char> assigned(kept.size(), 0);
	for (size_t i = 0; i < kept.size(); ++i) {
		if (assigned[i]) {
			continue;
		}
		std::vector<std::vector<glm::vec2>> holes;
		for (size_t j = i + 1; j < kept.size(); ++j) {
			if (assigned[j]) {
				continue;
			}
			if (loopInside(kept[j], kept[i])) {
				holes.push_back(kept[j]);
				assigned[j] = 1;
			}
		}
		assigned[i] = 1;
		TraceShape shape;
		classifyIsland(fg, kept[i], holes, s, work, shape, plate.fillStyle);
		if (!shape.path.empty()) {
			plate.shapes.push_back(std::move(shape));
		}
	}
}

} // namespace detail
} // namespace trace
} // namespace rigkit
