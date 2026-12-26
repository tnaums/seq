const std = @import("std");
const Io = std.Io;

const seq = @import("root.zig");
const bit = @import("bit.zig");
const biomolecule = enum { dna, protein };

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const gpa = init.gpa;

    var bm: biomolecule = undefined;
    
    const argv = try init.minimal.args.toSlice(init.arena.allocator());
    if (argv.len != 3) {
        std.debug.print("Usage: {s} <dna|protein> <filename>\n", .{argv[0]});
        return;
    }

    if (std.mem.eql(u8, argv[1], "dna")) {
        bm = biomolecule.dna;
    } else if (std.mem.eql(u8, argv[1], "protein")) {
        bm = biomolecule.protein;
    } else {
        std.debug.print("Biomolecule type {s} not supported.\nTry 'dna' or 'protein'\n", .{argv[1]});
        return;
    }
    
    const filepath = argv[2];

    const file = try std.Io.Dir.cwd().openFile(io, filepath, .{});
    defer file.close(io);

    var buffer: [1024]u8 = undefined;
    var stdout_impl = std.Io.File.stdout().writer(io, &buffer);
    const stdout_writer = &stdout_impl.interface;

    switch (bm) {
        .dna => {
            var queue: std.Io.Queue(bit.DNA) = .init(&.{});
            var producer_task = try init.io.concurrent(bit.parseDNAfasta, .{ io, gpa, &queue, file });
            defer producer_task.cancel(io) catch {};

            while (true) {
                 var myDNA = queue.getOne(io) catch |err| switch (err) {
                     error.Closed => break,
                     error.Canceled => return,
                 };
                defer myDNA.deinit(gpa);
                try stdout_writer.print("{f}", .{myDNA});
                var i: u16 = 0;
                while (i < myDNA.sequence.len - 2) : (i += 3) {
                    const codon: u6 = @as(u6, myDNA.sequence[i]) << 4 | @as(u6, myDNA.sequence[i + 1]) << 2 | @as(u6, myDNA.sequence[i + 2]) << 0;
         
//                    std.debug.print("{b:0>2}_{b:0>2}_{b:0>2} ", .{myDNA.sequence[i], myDNA.sequence[i+1], myDNA.sequence[i+2]});
//                    std.debug.print("{b:0>6} ", .{codon});
//                    std.debug.print("\n", .{});
                    const e: bit.Codons = @fromBackingInt(codon);
                    try stdout_writer.print("{c}", .{bit.geneticCode.get(e)});
                }
                try stdout_writer.print("\n\n", .{});
            }
            const aa = bit.geneticCode.get(bit.Codons.AAA);

            const codonEnum: bit.Codons = @fromBackingInt(0b00_00_01);
            try stdout_writer.print("aa: {c}\n", .{aa});
            try stdout_writer.print("aa: {}\n", .{codonEnum});
        },
        .protein => {
            std.debug.print("Protein type stuff here.\n", .{});
            var storage: [4]seq.Protein = undefined; // ring buffer for queue
            var queue: std.Io.Queue(seq.Protein) = .init(&storage);
            var producer_task = try init.io.concurrent(seq.parseProtein, .{ init.io, init.gpa, &queue, file });
            defer producer_task.cancel(init.io) catch {};
            var massiest: f32 = 0;
            var counter: u32 = 0;

            const t_start = std.Io.Timestamp.now(init.io, .awake);
            while (true) {
                var myProtein = queue.getOne(init.io) catch |err| switch (err) {
                    error.Closed => break,
                    error.Canceled => return,
                };
                defer myProtein.deinit(init.gpa);
                counter += 1;

                if (myProtein.mass > massiest) {
                    massiest = myProtein.mass;
                    try stdout_writer.print("{f}\n", .{myProtein});
                    try stdout_writer.flush();
                }
            }
            try stdout_writer.print(
                "elapsed time: {d} μs\n",
                .{t_start.durationTo(std.Io.Timestamp.now(io, .awake)).toMicroseconds()}
            );
            try stdout_writer.print(
                "Largest mass was: {d:.2} kDa\n",
                .{massiest}
                );
        },
    }

    const counted = try seq.countSequencesFasta(io, filepath);
    try stdout_writer.print("{d} sequences counted.\n", .{counted});
    try stdout_writer.flush();
}


            // var all = std.ArrayList(seq.DNA).empty;
            // defer {
            //     for (all.items) |item| {
            //         item.deinit(gpa);
            //     }
            //     all.deinit(gpa);
            // }

            // var queue: std.Io.Queue(seq.DNA) = .init(&.{});
            // var producer_task = try init.io.concurrent(seq.parseDNAfasta, .{ io, gpa, &queue, file });
            // defer producer_task.cancel(io) catch {};

            // while (true) {
            //     var myDNA = queue.getOne(io) catch |err| switch (err) {
            //         error.Closed => break,
            //         error.Canceled => return,
            //     };

            //     if (myDNA.validateDNA()) {
            //         try myDNA.mapDNA(gpa, stdout_writer, seq.readingframe.fwd1);
            //         try all.append(gpa, myDNA);
            //     } else {
            //         std.debug.print("Sequence {s} is not a valid DNA sequence.\n", .{myDNA.header});
            //         myDNA.deinit(gpa);
            //     }
            // }
