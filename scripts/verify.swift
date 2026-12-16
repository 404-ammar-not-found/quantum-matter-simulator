import AVFoundation

struct Scene: Decodable {
    let system, shot: String
    let width, height, frames, fps: Int
}
func check(_ good: Bool, _ message: String) throws {
    if !good { throw NSError(domain: "Render verification", code: 1,
                             userInfo: [NSLocalizedDescriptionKey: message]) }
}
func verify(_ file: String) throws {
    let d = try JSONDecoder().decode(Scene.self, from: Data(contentsOf: URL(fileURLWithPath: file)))
    let system = d.system.split(separator: "_")[0]
    let base = URL(fileURLWithPath: "output/\(system)/\(d.shot)")
    let movie = base.appendingPathExtension("mp4")
    let note = try String(contentsOf: base.appendingPathExtension("md"), encoding: .utf8)
    try check(note.contains(movie.lastPathComponent), "missing link in notes")
    let asset = AVURLAsset(url: movie)
    guard let track = asset.tracks(withMediaType: .video).first,
          let format = (track.formatDescriptions as? [CMFormatDescription])?.first else {
        try check(false, "no video track"); return
    }
    try check(CMFormatDescriptionGetMediaSubType(format) == kCMVideoCodecType_H264, "not H.264")
    let reader = try AVAssetReader(asset: asset)
    let output = AVAssetReaderTrackOutput(track: track, outputSettings: [
        kCVPixelBufferPixelFormatTypeKey as String: kCVPixelFormatType_32BGRA])
    reader.add(output)
    try check(reader.startReading(), "decoder failed to start")
    var count = 0
    while let sample = output.copyNextSampleBuffer() {
        guard let b = sample.imageBuffer else { try check(false, "missing image"); return }
        try check(CVPixelBufferGetWidth(b) == d.width && CVPixelBufferGetHeight(b) == d.height, "dimensions")
        try check(abs(sample.presentationTimeStamp.seconds - Double(count)/Double(d.fps)) < 0.001, "timestamp")
        if count == 0 || count == d.frames/2 || count == d.frames-1 {
            try check(CVPixelBufferLockBaseAddress(b, .readOnly) == kCVReturnSuccess, "pixel lock")
            defer { CVPixelBufferUnlockBaseAddress(b, .readOnly) }
            let bytes = CVPixelBufferGetBaseAddress(b)!.assumingMemoryBound(to: UInt8.self)
            var peak: UInt8 = 0
            for y in stride(from: 0, to: d.height, by: 3) {
                let row = bytes + y * CVPixelBufferGetBytesPerRow(b)
                for x in stride(from: 0, to: d.width, by: 3) {
                    peak = max(peak, row[4*x], row[4*x+1], row[4*x+2])
                }
            }
            try check(peak > 32, "dark frame \(count), peak \(peak)")
        }
        count += 1
    }
    try check(reader.status == .completed && count == d.frames, "incomplete decode: \(count) frames")
    try check(abs(asset.duration.seconds - Double(count)/Double(d.fps)) < 0.001, "duration")
    print("Verified \(movie.lastPathComponent): \(count) frames, \(asset.duration.seconds) s")
}
for file in CommandLine.arguments.dropFirst() {
    do { try autoreleasepool { try verify(file) } }
    catch { fputs("\(file): \(error.localizedDescription)\n", stderr); exit(1) }
}
