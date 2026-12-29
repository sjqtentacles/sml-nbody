(* nbody.sml

   Implementation of NBODY on top of Glm.Vec2.  Pure and basis-only beyond the
   vendored sml-glm. *)

structure NBody :> NBODY =
struct
  structure V = struct
    type t = Glm.Vec2.t
    val v        = Glm.Vec2.v
    val x        = Glm.Vec2.x
    val y        = Glm.Vec2.y
    val zero     = Glm.Vec2.zero
    val add      = Glm.Vec2.add
    val sub      = Glm.Vec2.sub
    val scale    = Glm.Vec2.scale
    val dot      = Glm.Vec2.dot
    val length   = Glm.Vec2.length
    val lengthSq = Glm.Vec2.lengthSq
    val dist     = Glm.Vec2.dist
  end

  type body = { pos : V.t, vel : V.t, mass : real }

  (* An axis-aligned box, edges included. *)
  type box = { minx : real, maxx : real, miny : real, maxy : real }

  (* A node carries its aggregate mass, center of mass, side length (`size`,
     used for the opening-angle test) and the box it occupies, which contains
     every body below it.  A bucket holds distinct bodies that subdivision
     cannot usefully separate; they are always summed one by one. *)
  datatype tree =
      Empty
    | Leaf of { com : V.t, mass : real }
    | Bucket of { com : V.t, mass : real, bodies : (V.t * real) list }
    | Node of { com : V.t, mass : real, size : real, box : box,
                nw : tree, ne : tree, sw : tree, se : tree }

  fun treeMass Empty = 0.0
    | treeMass (Leaf { mass, ... }) = mass
    | treeMass (Bucket { mass, ... }) = mass
    | treeMass (Node { mass, ... }) = mass

  fun treeCom Empty = V.zero
    | treeCom (Leaf { com, ... }) = com
    | treeCom (Bucket { com, ... }) = com
    | treeCom (Node { com, ... }) = com

  (* mass-weighted combination of two (com, mass) aggregates *)
  fun combine ((c1, m1), (c2, m2)) =
    let val m = m1 + m2
    in if Real.== (m, 0.0) then (V.zero, 0.0)
       else (V.scale (1.0 / m, V.add (V.scale (m1, c1), V.scale (m2, c2))), m)
    end

  (* Smallest box containing every body position. *)
  fun extent (b : body, bs : body list) : box =
    let
      val p0 = #pos b
      fun go ([], minx, maxx, miny, maxy) =
            { minx = minx, maxx = maxx, miny = miny, maxy = maxy }
        | go ((b' : body) :: r, minx, maxx, miny, maxy) =
            let val p = #pos b'
            in go (r, Real.min (minx, V.x p), Real.max (maxx, V.x p),
                      Real.min (miny, V.y p), Real.max (maxy, V.y p)) end
    in go (bs, V.x p0, V.x p0, V.y p0, V.y p0) end

  (* Levels of subdivision before the bodies left in a cell become a bucket. *)
  val maxDepth = 64

  fun bucket (bodies : body list) =
    let
      val pts = List.map (fn b => (#pos b, #mass b)) bodies
      val (com, mass) =
        List.foldl (fn (p, acc) => combine (acc, p)) (V.zero, 0.0) pts
    in Bucket { com = com, mass = mass, bodies = pts } end

  (* Recursively partition `bodies` within the square (center, half). *)
  fun buildIn (depth, center, half) (bodies : body list) =
    case bodies of
        [] => Empty
      | [b] => Leaf { com = #pos b, mass = #mass b }
      | b :: rest =>
          let
            val p0 = #pos b
            fun coincident (b' : body) =
              Real.== (V.x (#pos b'), V.x p0)
              andalso Real.== (V.y (#pos b'), V.y p0)
          in
            if List.all coincident rest then
              (* one point mass, exactly where the bodies are *)
              Leaf { com = p0
                   , mass = List.foldl (fn (b', m) => m + #mass b') 0.0 bodies }
            else if depth >= maxDepth then bucket bodies
            else
              let
                val cx = V.x center and cy = V.y center
                val h2 = 0.5 * half
                fun quad (b' : body) =
                  let val p = #pos b'
                  in if V.x p >= cx
                     then (if V.y p >= cy then 1 else 3)   (* NE : SE *)
                     else (if V.y p >= cy then 0 else 2)   (* NW : SW *)
                  end
                fun pick q = List.filter (fn b' => quad b' = q) bodies
                fun sub (x, y, q) =
                  buildIn (depth + 1, V.v (x, y), h2) (pick q)
                val nw = sub (cx - h2, cy + h2, 0)
                val ne = sub (cx + h2, cy + h2, 1)
                val sw = sub (cx - h2, cy - h2, 2)
                val se = sub (cx + h2, cy - h2, 3)
                val (com, mass) =
                  List.foldl combine (V.zero, 0.0)
                    [ (treeCom nw, treeMass nw), (treeCom ne, treeMass ne)
                    , (treeCom sw, treeMass sw), (treeCom se, treeMass se) ]
                (* The cell, widened to the bodies' own extent: the rounded
                   cell edges alone could leave a body just outside. *)
                val e = extent (b, rest)
                val box = { minx = Real.min (#minx e, cx - half)
                          , maxx = Real.max (#maxx e, cx + half)
                          , miny = Real.min (#miny e, cy - half)
                          , maxy = Real.max (#maxy e, cy + half) }
              in Node { com = com, mass = mass, size = 2.0 * half, box = box
                      , nw = nw, ne = ne, sw = sw, se = se } end
          end

  fun build [] = Empty
    | build (bodies as b :: bs) =
        let
          val { minx, maxx, miny, maxy } = extent (b, bs)
          val cx = 0.5 * (minx + maxx)
          val cy = 0.5 * (miny + maxy)
          val half = 0.5 * Real.max (maxx - minx, maxy - miny)
        in
          if Real.isFinite cx andalso Real.isFinite cy
             andalso Real.isFinite (2.0 * half)
          then buildIn (0, V.v (cx, cy), half) bodies
          else
            (* no finite bounding square to subdivide: keep the direct sum *)
            bucket bodies
        end

  (* Acceleration at `point` from a point mass `m` at `com`. *)
  fun pull g (com, m) point =
    let
      val r = V.sub (com, point)
      val r2 = V.lengthSq r
    in
      if Real.== (r2, 0.0) then V.zero
      else V.scale (g * m / (r2 * Math.sqrt r2), r)
    end

  fun directAccel g bodies point =
    List.foldl
      (fn (b, acc) => V.add (acc, pull g (#pos b, #mass b) point))
      V.zero bodies

  fun bhAccel { g, theta } tree point =
    let
      val px = V.x point and py = V.y point
      fun inside ({ minx, maxx, miny, maxy } : box) =
        minx <= px andalso px <= maxx andalso miny <= py andalso py <= maxy
      fun acc Empty = V.zero
        | acc (Leaf { com, mass }) = pull g (com, mass) point
        | acc (Bucket { bodies, ... }) =
            List.foldl (fn (b, a) => V.add (a, pull g b point)) V.zero bodies
        | acc (Node { com, mass, size, box, nw, ne, sw, se }) =
            let val d = V.dist (point, com)
            in
              (* A node around the query point may contain the very body being
                 accelerated, so it is always opened, whatever theta is. *)
              if not (inside box) andalso d > 0.0 andalso size / d < theta
              then pull g (com, mass) point
              else V.add (V.add (acc nw, acc ne), V.add (acc sw, acc se))
            end
    in acc tree end

  (* ---- velocity Verlet (leapfrog) over all bodies ---- *)

  (* mkField builds, from the current bodies, the acceleration field a(point). *)
  fun vverlet mkField dt bodies =
    let
      val f0 = mkField bodies
      val a0 = List.map (fn b => f0 (#pos b)) bodies
      val bodies1 =
        ListPair.map
          (fn (b, a) =>
             { pos = V.add (#pos b,
                       V.add (V.scale (dt, #vel b), V.scale (0.5 * dt * dt, a)))
             , vel = #vel b, mass = #mass b })
          (bodies, a0)
      val f1 = mkField bodies1
      val a1 = List.map (fn b => f1 (#pos b)) bodies1
      fun finish (b1 :: bs1, a0i :: a0s, a1i :: a1s) =
            { pos = #pos b1
            , vel = V.add (#vel b1, V.scale (0.5 * dt, V.add (a0i, a1i)))
            , mass = #mass b1 } :: finish (bs1, a0s, a1s)
        | finish _ = []
    in finish (bodies1, a0, a1) end

  fun stepDirect g dt bodies =
    vverlet (fn bs => directAccel g bs) dt bodies

  fun stepBH { g, theta } dt bodies =
    vverlet (fn bs => bhAccel { g = g, theta = theta } (build bs)) dt bodies

  fun stepNDirect g dt n bodies =
    if n <= 0 then bodies else stepNDirect g dt (n - 1) (stepDirect g dt bodies)

  fun stepNBH params dt n bodies =
    if n <= 0 then bodies
    else stepNBH params dt (n - 1) (stepBH params dt bodies)

  (* ---- diagnostics ---- *)

  fun totalMomentum (bodies : body list) =
    List.foldl (fn (b, acc) => V.add (acc, V.scale (#mass b, #vel b)))
      V.zero bodies

  fun centerOfMass (bodies : body list) =
    let
      val (com, _) =
        List.foldl (fn (b, acc) => combine (acc, (#pos b, #mass b)))
          (V.zero, 0.0) bodies
    in com end

  fun kineticEnergy (bodies : body list) =
    List.foldl (fn (b, acc) => acc + 0.5 * #mass b * V.lengthSq (#vel b))
      0.0 bodies

  fun potentialEnergy g (bodies : body list) =
    let
      fun pairs ([], acc) = acc
        | pairs ((b : body) :: rest, acc) =
            let
              val s =
                List.foldl
                  (fn (b', a) =>
                     let val d = V.dist (#pos b, #pos b')
                     in (* coincident bodies do not interact; see `pull` *)
                        if Real.== (d, 0.0) then a
                        else a - g * #mass b * #mass b' / d end)
                  0.0 rest
            in pairs (rest, acc + s) end
    in pairs (bodies, 0.0) end

  fun totalEnergy g bodies = kineticEnergy bodies + potentialEnergy g bodies
end
