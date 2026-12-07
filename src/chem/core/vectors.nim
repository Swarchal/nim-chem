## Small 2D and 3D vector helpers, shared by `geometry`, `depict` and `svg`.
## Internal: `chem` doesn't export this module.
##
## `Vec3` has the same fields as `mol.Point3`, and Nim tuples with the same
## fields are the same type, so these work on atom coordinates directly.

import std/math

type
  Vec2* = tuple[x, y: float]
  Vec3* = tuple[x, y, z: float]

# ---------------------------------------------------------------------------
# 2D

func `+`*(a, b: Vec2): Vec2 =
  (a.x + b.x, a.y + b.y)

func `-`*(a, b: Vec2): Vec2 =
  (a.x - b.x, a.y - b.y)

func `*`*(a: Vec2, k: float): Vec2 =
  (a.x * k, a.y * k)

func len*(a: Vec2): float =
  hypot(a.x, a.y)

func cross*(a, b: Vec2): float =
  ## The z component of the 3D cross product.
  a.x * b.y - a.y * b.x

func unit*(a: Vec2): Vec2 =
  ## `a` scaled to length 1, or the zero vector if `a` is zero.
  let length = len(a)
  if length == 0:
    (0.0, 0.0)
  else:
    a * (1 / length)

func normal*(a: Vec2): Vec2 =
  ## The unit vector at 90° anticlockwise from `a`.
  unit((-a.y, a.x))

func dir*(angle: float): Vec2 =
  ## The unit vector at `angle` radians.
  (cos(angle), sin(angle))

func angleOf*(a: Vec2): float =
  arctan2(a.y, a.x)

func rotate*(a: Vec2, angle: float): Vec2 =
  let (c, s) = (cos(angle), sin(angle))
  (a.x * c - a.y * s, a.x * s + a.y * c)

# ---------------------------------------------------------------------------
# 3D

func `+`*(a, b: Vec3): Vec3 =
  (a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*(a, b: Vec3): Vec3 =
  (a.x - b.x, a.y - b.y, a.z - b.z)

func `*`*(a: Vec3, k: float): Vec3 =
  (a.x * k, a.y * k, a.z * k)

func dot*(a, b: Vec3): float =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*(a, b: Vec3): Vec3 =
  (a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func norm*(a: Vec3): float =
  sqrt(dot(a, a))

func unit*(a: Vec3): Vec3 =
  ## `a` scaled to length 1, or the zero vector if `a` is zero.
  let length = norm(a)
  if length == 0:
    a
  else:
    a * (1 / length)
