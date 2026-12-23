const std = @import("std");
const Io = std.Io;

const seq = @import("root.zig");

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const gpa = init.gpa;

    const filepath = "sequences/truncated.fa";

    const file = try std.Io.Dir.cwd().openFile(io, filepath, .{});
    defer file.close(io);

    var buffer: [1024]u8 = undefined;
    var stdout_impl = std.Io.File.stdout().writer(io, &buffer);
    const stdout_writer = &stdout_impl.interface;

    var all = std.ArrayList(seq.DNA).empty;
    defer {
        for (all.items) |item| {
            item.deinit(gpa);
        }
        all.deinit(gpa);
    }

    var queue: std.Io.Queue(seq.DNA) = .init(&.{});
    var producer_task = try init.io.concurrent(seq.parseDNAfasta, .{ io, gpa, &queue, file });
    defer producer_task.cancel(io) catch {};

    while (true) {
        var myDNA = queue.getOne(io) catch |err| switch (err) {
            error.Closed => break,
            error.Canceled => return,
        };

        if (myDNA.validateDNA()) {
            try myDNA.mapDNA(gpa, stdout_writer, seq.readingframe.fwd1);
            try all.append(gpa, myDNA);
        } else {
            std.debug.print("Sequence {s} is not a valid DNA sequence.\n", .{myDNA.header});
            myDNA.deinit(gpa);
        }
    }

    const counted = try seq.countSequencesFasta(io, filepath);
    try stdout_writer.print("{d} sequences counted.\n", .{counted});
    try stdout_writer.flush();
}
