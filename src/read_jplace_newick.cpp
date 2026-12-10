#include "read_jplace_newick.hpp"
#include "remote_file_helper.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/error_data.hpp"
#include "duckdb/common/vector_size.hpp"
#include "utf8proc_wrapper.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

#include "miint_named_parameter.hpp"

#include <cstring>
#include <vector>

namespace duckdb {

namespace {

// A jplace file's JSON, read for its top-level "tree" member. The whole text is checked as
// read_json checks it, so a file read_jplace refuses is refused here too; every other value
// is skipped without being kept.
class JplaceTreeReader {
public:
	JplaceTreeReader(const std::string &text, const std::string &path) : s(text), path(path) {
	}

	std::string TopLevelTree() {
		// A UTF-8 byte-order mark is read past, as read_json reads past it.
		if (s.compare(0, 3, "\xEF\xBB\xBF") == 0) {
			pos = 3;
		}
		SkipWs();
		if (pos >= s.size() || s[pos] != '{') {
			Malformed("expected a JSON object");
		}
		pos++;
		bool found = false;
		std::string tree;
		SkipWs();
		if (pos < s.size() && s[pos] == '}') {
			pos++;
		} else {
			while (true) {
				SkipWs();
				std::string key;
				ReadString(&key);
				SkipWs();
				Expect(':');
				SkipWs();
				if (key == "tree") {
					if (found) {
						throw IOException("Jplace file '%s': duplicate 'tree' field", path);
					}
					if (pos < s.size() && s[pos] != '"') {
						throw IOException("Jplace file '%s': 'tree' field value is not a string", path);
					}
					ReadString(&tree);
					found = true;
				} else {
					SkipValue();
				}
				if (AtContainerEnd('}')) {
					break;
				}
			}
		}
		SkipWs();
		if (pos != s.size()) {
			Malformed("unexpected character after the JSON object");
		}
		if (!found) {
			throw IOException("Jplace file '%s' does not contain a 'tree' field", path);
		}
		if (tree.empty()) {
			throw IOException("Jplace file '%s': 'tree' field is empty", path);
		}
		return tree;
	}

private:
	const std::string &s;
	const std::string &path;
	size_t pos = 0;

	[[noreturn]] void Malformed(const std::string &what) const {
		throw IOException("Jplace file '%s': malformed JSON at byte %llu: %s", path,
		                  static_cast<unsigned long long>(pos + 1), what);
	}

	void SkipWs() {
		while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t' || s[pos] == '\n' || s[pos] == '\r')) {
			pos++;
		}
	}

	void Expect(char c) {
		if (pos >= s.size()) {
			Malformed("unexpected end of data");
		}
		if (s[pos] != c) {
			Malformed(std::string("expected '") + c + "'");
		}
		pos++;
	}

	// After a member or element: true past the container's closing character, false past a ','.
	bool AtContainerEnd(char close) {
		SkipWs();
		if (pos >= s.size()) {
			Malformed("unexpected end of data");
		}
		if (s[pos] == ',') {
			pos++;
			return false;
		}
		if (s[pos] == close) {
			pos++;
			return true;
		}
		Malformed(std::string("expected ',' or '") + close + "'");
	}

	uint32_t ReadHex4() {
		uint32_t value = 0;
		for (int i = 0; i < 4; i++, pos++) {
			if (pos >= s.size()) {
				Malformed("unexpected end of data");
			}
			const char c = s[pos];
			value <<= 4;
			if (c >= '0' && c <= '9') {
				value |= static_cast<uint32_t>(c - '0');
			} else if (c >= 'a' && c <= 'f') {
				value |= static_cast<uint32_t>(c - 'a' + 10);
			} else if (c >= 'A' && c <= 'F') {
				value |= static_cast<uint32_t>(c - 'A' + 10);
			} else {
				Malformed("invalid \\u escape");
			}
		}
		return value;
	}

	static void AppendUtf8(uint32_t cp, std::string &out) {
		if (cp < 0x80) {
			out.push_back(static_cast<char>(cp));
		} else if (cp < 0x800) {
			out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
			out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
		} else if (cp < 0x10000) {
			out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
			out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
			out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
		} else {
			out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
			out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
			out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
			out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
		}
	}

	// A string at pos, decoded into *out, or only checked when out is null.
	void ReadString(std::string *out) {
		Expect('"');
		const size_t start = pos;
		while (true) {
			if (pos >= s.size()) {
				Malformed("unexpected end of data in a string");
			}
			const auto c = static_cast<unsigned char>(s[pos]);
			if (c == '"') {
				// Escapes are ASCII, so the raw bytes are UTF-8 exactly when the decoded text is.
				if (!Utf8Proc::IsValid(s.data() + start, pos - start)) {
					pos = start;
					Malformed("invalid UTF-8 in a string");
				}
				pos++;
				return;
			}
			if (c < 0x20) {
				Malformed("control character in a string");
			}
			if (c != '\\') {
				if (out) {
					out->push_back(static_cast<char>(c));
				}
				pos++;
				continue;
			}
			pos++;
			if (pos >= s.size()) {
				Malformed("unexpected end of data in a string");
			}
			const char e = s[pos];
			char decoded = 0;
			switch (e) {
			case '"':
			case '\\':
			case '/':
				decoded = e;
				break;
			case 'b':
				decoded = '\b';
				break;
			case 'f':
				decoded = '\f';
				break;
			case 'n':
				decoded = '\n';
				break;
			case 'r':
				decoded = '\r';
				break;
			case 't':
				decoded = '\t';
				break;
			case 'u': {
				pos++;
				uint32_t cp = ReadHex4();
				if (cp >= 0xDC00 && cp <= 0xDFFF) {
					Malformed("low surrogate without a high surrogate");
				}
				if (cp >= 0xD800 && cp <= 0xDBFF) {
					if (pos + 1 >= s.size() || s[pos] != '\\' || s[pos + 1] != 'u') {
						Malformed("high surrogate without a low surrogate");
					}
					pos += 2;
					const uint32_t low = ReadHex4();
					if (low < 0xDC00 || low > 0xDFFF) {
						Malformed("high surrogate without a low surrogate");
					}
					cp = 0x10000 + ((cp - 0xD800) << 10) + (low - 0xDC00);
				}
				if (out) {
					AppendUtf8(cp, *out);
				}
				continue;
			}
			default:
				Malformed(std::string("invalid escape '\\") + e + "'");
			}
			if (out) {
				out->push_back(decoded);
			}
			pos++;
		}
	}

	void SkipDigits() {
		const size_t start = pos;
		while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
			pos++;
		}
		if (pos == start) {
			Malformed("invalid number");
		}
	}

	// A number, true, false or null.
	void SkipScalar() {
		for (const char *literal : {"true", "false", "null"}) {
			if (s.compare(pos, std::strlen(literal), literal) == 0) {
				pos += std::strlen(literal);
				return;
			}
		}
		if (pos < s.size() && s[pos] == '-') {
			pos++;
		}
		if (pos < s.size() && s[pos] == '0') {
			pos++;
		} else if (pos < s.size() && s[pos] >= '1' && s[pos] <= '9') {
			SkipDigits();
		} else {
			Malformed(pos >= s.size() ? "unexpected end of data" : "unexpected character");
		}
		if (pos < s.size() && s[pos] == '.') {
			pos++;
			SkipDigits();
		}
		if (pos < s.size() && (s[pos] == 'e' || s[pos] == 'E')) {
			pos++;
			if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) {
				pos++;
			}
			SkipDigits();
		}
	}

	// One value of any kind, checked and not kept. Nesting is tracked on a stack, not by
	// recursion, so a deeply nested file cannot exhaust the call stack.
	void SkipValue() {
		std::vector<char> open;
		while (true) {
			SkipWs();
			if (pos >= s.size()) {
				Malformed("unexpected end of data");
			}
			const char c = s[pos];
			bool value_done = true;
			if (c == '{' || c == '[') {
				pos++;
				SkipWs();
				const char close = c == '{' ? '}' : ']';
				if (pos < s.size() && s[pos] == close) {
					pos++;
				} else {
					open.push_back(close);
					if (close == '}') {
						ReadString(nullptr);
						SkipWs();
						Expect(':');
					}
					value_done = false;
				}
			} else if (c == '"') {
				ReadString(nullptr);
			} else {
				SkipScalar();
			}
			if (!value_done) {
				continue;
			}
			// Close every container the value ended, until one takes another member.
			while (!open.empty()) {
				const char close = open.back();
				if (AtContainerEnd(close)) {
					open.pop_back();
					continue;
				}
				if (close == '}') {
					SkipWs();
					ReadString(nullptr);
					SkipWs();
					Expect(':');
				}
				break;
			}
			if (open.empty()) {
				return;
			}
		}
	}
};

} // namespace

// The top-level "tree" member of a jplace file (Matsen et al., 2012), decoded as JSON.
std::string ReadJplaceNewickTableFunction::ExtractTreeFromJplaceContent(const std::string &content,
                                                                        const std::string &path) {
	return JplaceTreeReader(content, path).TopLevelTree();
}

ReadJplaceNewickTableFunction::Data::Data(const std::vector<std::string> &paths, bool include_fp)
    : file_paths(paths), include_filepath(include_fp) {
	ReadNewickTableFunction::GetSchema(names, types, include_filepath);
}

unique_ptr<FunctionData> ReadJplaceNewickTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                             vector<LogicalType> &return_types,
                                                             vector<Identifier> &names) {
	FileSystem &fs = FileSystem::GetFileSystem(context);

	std::vector<std::string> file_paths;

	if (input.inputs[0].IsNull()) {
		throw InvalidInputException("read_jplace_newick: first argument cannot be NULL");
	}
	if (input.inputs[0].type().id() == LogicalTypeId::VARCHAR) {
		auto result = ExpandGlobPatternWithInfo(fs, context, input.inputs[0].ToString());
		file_paths = std::move(result.paths);
	} else if (input.inputs[0].type().id() == LogicalTypeId::LIST) {
		file_paths = ExpandPathList(fs, input.inputs[0], "read_jplace_newick");
	} else {
		throw InvalidInputException("read_jplace_newick: first argument must be VARCHAR or VARCHAR[]");
	}

	// Validate files exist (skip remote paths)
	for (const auto &path : file_paths) {
		if (!miint::RemoteFileHelper::IsRemotePath(path) && !fs.FileExists(path)) {
			throw IOException("File not found: " + path);
		}
	}

	bool include_filepath = ParseIncludeFilepathParameter(input.named_parameters);

	auto data = duckdb::make_uniq<Data>(file_paths, include_filepath);

	for (const auto &name : data->names) {
		names.emplace_back(name);
	}
	for (const auto &type : data->types) {
		return_types.emplace_back(type);
	}

	return data;
}

unique_ptr<GlobalTableFunctionState> ReadJplaceNewickTableFunction::InitGlobal(ClientContext &context,
                                                                               TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);
	return duckdb::make_uniq<GlobalState>(data.file_paths, fs);
}

unique_ptr<LocalTableFunctionState> ReadJplaceNewickTableFunction::InitLocal(ExecutionContext &context,
                                                                             TableFunctionInitInput &input,
                                                                             GlobalTableFunctionState *global_state) {
	return duckdb::make_uniq<LocalState>();
}

void ReadJplaceNewickTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	auto &global_state = data_p.global_state->Cast<GlobalState>();
	auto &local_state = data_p.local_state->Cast<LocalState>();

	idx_t output_idx = 0;

	while (output_idx < STANDARD_VECTOR_SIZE) {
		// Emit remaining rows from current file
		if (local_state.current_row_idx < local_state.current_rows.size()) {
			size_t rows_to_output = std::min<size_t>(STANDARD_VECTOR_SIZE - output_idx,
			                                         local_state.current_rows.size() - local_state.current_row_idx);

			ReadNewickTableFunction::EmitNodeRows(local_state.current_rows, local_state.current_row_idx, rows_to_output,
			                                      output, output_idx, bind_data.include_filepath,
			                                      local_state.current_filepath);

			output_idx += rows_to_output;
			local_state.current_row_idx += rows_to_output;
			continue;
		}

		// Claim next file
		std::string path;
		{
			std::lock_guard<std::mutex> guard(global_state.lock);
			if (global_state.next_file_idx >= global_state.file_paths.size()) {
				break;
			}
			path = global_state.file_paths[global_state.next_file_idx];
			global_state.next_file_idx++;
		}

		local_state.current_filepath = path;

		// Read jplace file as text, extract tree string, parse newick
		std::string content = ReadNewickTableFunction::ReadNewickFile(global_state.fs, path);
		std::string newick_str = ExtractTreeFromJplaceContent(content, path);
		miint::NewickTree tree;
		try {
			// Some jplace files number edges [N] rather than {N}. Strict: an [N] where no edge
			// number can go fails, since a placement could not join to the edge it numbers.
			tree = miint::NewickTree::parse(newick_str, miint::NewickTree::BracketEdgeIds::Strict);
		} catch (const std::exception &e) {
			throw IOException("Error parsing tree from jplace file '%s': %s", path, ErrorData(e).RawMessage());
		}
		local_state.current_rows = ReadNewickTableFunction::TreeToRows(tree);
		local_state.current_row_idx = 0;
	}

	output.SetChildCardinality(output_idx);
}

TableFunction ReadJplaceNewickTableFunction::GetFunction() {
	auto tf = TableFunction("read_jplace_newick", {LogicalType::ANY}, Execute, Bind, InitGlobal, InitLocal);
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	return tf;
}

void ReadJplaceNewickTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
