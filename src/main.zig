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
    var producer_task = try init.io.concurrent(seq.parseDNA, .{ io, gpa, &queue, file });
    defer producer_task.cancel(io) catch {};
    while (true) {
        const myDNA = queue.getOne(io) catch |err| switch (err) {
            error.Closed => break,
            error.Canceled => return,
        };
//        defer myDNA.deinit(gpa);
        //        try myDNA.mapDNA(gpa, stdout_writer, seq.readingframe.fwd1);
        try all.append(gpa, myDNA);
    }
    try stdout_writer.print("{f}", .{all.items[0]});
    try stdout_writer.print("{f}", .{all.items[1]});    

    var combined = try all.items[0].ligate(&all.items[1], gpa);
    defer combined.deinit(gpa);
    try stdout_writer.print("{f}", .{combined});
    try combined.addTranslation(gpa);
    try stdout_writer.flush();
    try combined.printOrfs(stdout_writer, 100);    

}

test "simple test" {
    const gpa = std.testing.allocator;
    var list: std.ArrayList(i32) = .empty;
    defer list.deinit(gpa); // Try commenting this out and see if zig detects the memory leak!
    try list.append(gpa, 42);
    try std.testing.expectEqual(@as(i32, 42), list.pop());
}

test "fuzz example" {
    try std.testing.fuzz({}, testOne, .{});
}

fn testOne(context: void, smith: *std.testing.Smith) !void {
    _ = context;
    // Try command `zig build test --fuzz -Doptimize=ReleaseFast` to see if it manages to fail this test case!

    const gpa = std.testing.allocator;
    var list: std.ArrayList(u8) = .empty;
    defer list.deinit(gpa);
    while (!smith.eos()) switch (smith.value(enum { add_data, dup_data })) {
        .add_data => {
            const slice = try list.addManyAsSlice(gpa, smith.value(u4));
            smith.bytes(slice);
        },
        .dup_data => {
            if (list.items.len == 0) continue;
            if (list.items.len > std.math.maxInt(u32)) return error.SkipZigTest;
            const len = smith.valueRangeAtMost(u32, 1, @min(32, list.items.len));
            const off = smith.valueRangeAtMost(u32, 0, @intCast(list.items.len - len));
            try list.appendSlice(gpa, list.items[off..][0..len]);
            try std.testing.expectEqualSlices(
                u8,
                list.items[off..][0..len],
                list.items[list.items.len - len ..],
            );
        },
    };
}
