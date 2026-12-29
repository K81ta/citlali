// Build in an empty directory containing this file.
// npm install --no-save echarts@6.1.0 esbuild@0.25.12
// ./node_modules/.bin/esbuild echarts-entry.js --bundle --minify --format=iife --global-name=echarts --legal-comments=none --outfile=echarts.min.js
// Copy echarts/{LICENSE,NOTICE,licenses/LICENSE-d3}, zrender/LICENSE and tslib/LICENSE.txt alongside the bundle (LF).
import { use, init, connect } from "echarts/core";
import { LineChart, BarChart } from "echarts/charts";
import {
  GridComponent, TooltipComponent, AxisPointerComponent, LegendComponent,
  DataZoomInsideComponent, MarkAreaComponent, MarkLineComponent, AriaComponent,
} from "echarts/components";
import { SVGRenderer, CanvasRenderer } from "echarts/renderers";

use([
  LineChart, BarChart, GridComponent, TooltipComponent, AxisPointerComponent,
  LegendComponent, DataZoomInsideComponent, MarkAreaComponent, MarkLineComponent,
  AriaComponent, SVGRenderer, CanvasRenderer,
]);
export { init, connect };
