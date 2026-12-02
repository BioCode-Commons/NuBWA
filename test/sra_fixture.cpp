#include <insdc/sra.h>
#include <klib/rc.h>
#include <kdb/manager.h>
#include <vdb/cursor.h>
#include <vdb/database.h>
#include <vdb/manager.h>
#include <vdb/schema.h>
#include <vdb/table.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

static void check(rc_t rc)
{
    if (rc) {
        std::fprintf(stderr, "fixture VDB error: %u\n", rc);
        std::exit(1);
    }
}

static void add_technical_mate(VDBManager *manager, const char *path)
{
    VDatabase *database;
    VTable *table;
    VCursor *cursor;
    uint32_t column;
    const uint8_t types[] = {SRA_READ_TYPE_BIOLOGICAL | SRA_READ_TYPE_FORWARD,
                             SRA_READ_TYPE_TECHNICAL};
    check(VDBManagerOpenDBUpdate(manager, &database, nullptr, "%s", path));
    check(VDatabaseOpenTableUpdate(database, &table, "SEQUENCE"));
    check(VTableCreateCursorWrite(table, &cursor, kcmInsert));
    check(VCursorAddColumn(cursor, &column, "READ_TYPE"));
    check(VCursorOpen(cursor));
    check(VCursorOpenRow(cursor));
    check(VCursorWrite(cursor, column, 8, types, 0, 2));
    check(VCursorCommitRow(cursor));
    check(VCursorCloseRow(cursor));
    check(VCursorCommit(cursor));
    check(VCursorRelease(cursor));
    check(VTableRelease(table));
    check(VDatabaseRelease(database));
}

int main(int argc, char **argv)
{
    if (argc != 3) return 2;
    const bool long_reads = std::strcmp(argv[2], "long") == 0;
    const bool corrupt = std::strcmp(argv[2], "corrupt") == 0;
    const bool technical_quality = std::strcmp(argv[2], "technical-quality") == 0;
    const bool discarded_fragment = std::strcmp(argv[2], "discarded-fragment") == 0;
    const unsigned rows = technical_quality || discarded_fragment ? 2 :
        (std::strcmp(argv[2], "tiny") == 0 ? 1 : 32769);
    const char schema_text[] =
        "version 1; table fixture:reads #1 { "
        "column ascii READ; column U8 QUALITY; column U32 READ_START; "
        "column U32 READ_LEN; column U8 READ_TYPE; column U8 PLATFORM; };";
    VDBManager *manager;
    VSchema *schema;
    VTable *table;
    VCursor *cursor;
    check(VDBManagerMakeUpdate(&manager, nullptr));
    if (std::strcmp(argv[2], "technical-mate") == 0) {
        add_technical_mate(manager, argv[1]);
        check(VDBManagerRelease(manager));
        return 0;
    }
    check(VDBManagerMakeSchema(manager, &schema));
    check(VSchemaParseText(schema, "fixture", schema_text, sizeof(schema_text) - 1));
    check(VDBManagerCreateTable(manager, &table, schema, "fixture:reads", kcmCreate, "%s", argv[1]));
    check(VTableCreateCursorWrite(table, &cursor, kcmInsert));
    const char *columns[] = {"READ", "QUALITY", "READ_START", "READ_LEN", "READ_TYPE", "PLATFORM"};
    uint32_t column[6];
    for (unsigned i = 0; i < 6; ++i) check(VCursorAddColumn(cursor, &column[i], "%s", columns[i]));
    check(VCursorOpen(cursor));
    const uint32_t length = long_reads ? 10000 : 41;
    const std::string bases = std::string(length, 'A') + std::string(length, 'C') +
        std::string(length, 'G');
    const std::string quality(bases.size(), 30);
    const uint8_t platform = 2;
    for (unsigned spot = 1; spot <= rows; ++spot) {
        // Mixed spots on both sides of the decoder's block boundary.
        const bool mixed = !long_reads && spot >= 16382 && spot <= 16386;
        const bool orphan = mixed && spot == 16384;
        const bool technical = technical_quality && spot == rows;
        const bool bad_fragment = discarded_fragment && spot == rows;
        const uint32_t lengths[] = {length, length, (mixed && !orphan) || bad_fragment ? length : 0};
        const uint32_t starts[] = {0, length, (bad_fragment ? 3 : 2) * length};
        const uint8_t types[] = {static_cast<uint8_t>(!technical),
                                 static_cast<uint8_t>(!technical && !mixed),
                                 static_cast<uint8_t>(!technical && !bad_fragment)};
        const uint32_t total = lengths[0] + lengths[1] + lengths[2];
        check(VCursorOpenRow(cursor));
        check(VCursorWrite(cursor, column[0], 8, bases.data(), 0, total));
        const bool short_quality = (corrupt && spot == rows) || technical;
        check(VCursorWrite(cursor, column[1], 8, quality.data(), 0, total - short_quality));
        check(VCursorWrite(cursor, column[2], 32, starts, 0, 3));
        check(VCursorWrite(cursor, column[3], 32, lengths, 0, 3));
        check(VCursorWrite(cursor, column[4], 8, types, 0, 3));
        check(VCursorWrite(cursor, column[5], 8, &platform, 0, 1));
        check(VCursorCommitRow(cursor));
        check(VCursorCloseRow(cursor));
    }
    check(VCursorCommit(cursor));
    check(VCursorRelease(cursor));
    check(VTableRelease(table));
    check(VSchemaRelease(schema));
    check(VDBManagerRelease(manager));
}
